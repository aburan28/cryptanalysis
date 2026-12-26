#![forbid(unsafe_code)]

//! Zero-dependency core algorithms for Wave 97A:
//! `PRIME-CAYLEY-GRAPH-CHEEGER-MINCUT-ASTAR-METRIC-EC-WALL-20261225` (`EXP-PCAY-001`).
//!
//! Provides:
//! - Deterministic SplitMix64 PRNG and prime-field `E(F_p)` arithmetic with Montgomery batch inversion.
//! - Panel 1: 2D torus `(Z/mZ)^2` exact Manhattan `A*`, unidirectional BFS, and Fiedler Cheeger sweep cut.
//! - Panel 2: Exact binary-power Cayley graph `Cay(E(F_p), {+/- [2^j]G})` diameter, unidirectional BFS,
//!   and balanced bidirectional BFS (`MITM`) with exact `[k_rec]G == Q` verification.
//! - Panel 3A: Exact Cayley character spectrum, eigenvector residual verification, Cheeger lower bound,
//!   and Fiedler sweep-cut conductance for both `S_pow2` and matched `S_rand`.
//! - Panel 3B/3C: Exact `dist_Cay` via BFS, NAF Hamming weight, 4 candidate coordinate/landmark heuristics,
//!   Pearson `r`, ROC `AUC`, Miller-Madow `MI_bc`, metric distortion, and live batch-inverted `A*` / `ALT` probes.
//! - Panel 4: `W = 16` cycle-free negation-map Pollard rho with Brent cycle detection (`O(1)` RAM) and OLS regression.

use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap, VecDeque};

/// Deterministic SplitMix64 PRNG.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    #[must_use]
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }
}

/// Modular arithmetic helpers over prime `p < 2^62`.
#[inline]
#[must_use]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a as u128 + b as u128;
    (s % p as u128) as u64
}

#[inline]
#[must_use]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
#[must_use]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

#[must_use]
pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc: u64 = 1;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

/// Extended Euclidean modular inverse modulo `m` (returns `None` if not invertible).
#[must_use]
pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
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

/// Montgomery batch inversion modulo prime `p`. Zero entries map to `0`.
pub fn batch_inv_mod(vals: &[u64], p: u64, out: &mut Vec<u64>, prefix: &mut Vec<u64>) {
    let n = vals.len();
    out.clear();
    out.resize(n, 0);
    if n == 0 {
        return;
    }
    prefix.clear();
    prefix.resize(n, 1);
    let mut acc: u64 = 1;
    for i in 0..n {
        prefix[i] = acc;
        if vals[i] != 0 {
            acc = mod_mul(acc, vals[i], p);
        }
    }
    let mut inv_acc = mod_inv(acc, p).unwrap_or(0);
    for i in (0..n).rev() {
        if vals[i] != 0 {
            out[i] = mod_mul(inv_acc, prefix[i], p);
            inv_acc = mod_mul(inv_acc, vals[i], p);
        } else {
            out[i] = 0;
        }
    }
}

/// Deterministic Miller-Rabin primality test exact for all `u64`.
#[must_use]
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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
    let bases = [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022];
    'outer: for &a in &bases {
        if a % n == 0 {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

/// Tonelli-Shanks modular square root modulo odd prime `p`.
#[must_use]
pub fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    loop {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut t2 = mod_mul(t, t, p);
        while t2 != 1 {
            t2 = mod_mul(t2, t2, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
}

/// Bit-length of `n` (`0` for `0`, `ceil(log2(n+1))` otherwise).
#[inline]
#[must_use]
pub fn bit_len_u64(n: u64) -> u32 {
    64 - n.leading_zeros()
}

/// Affine point on a short Weierstrass curve `y^2 = x^3 + a x + b (mod p)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

/// Prime-order elliptic curve over `F_p`.
#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
    pub bits: u32,
}

impl Curve {
    #[must_use]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    #[must_use]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    #[must_use]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) | (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Infinity;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_add(y1, y1, self.p);
                    let inv = mod_inv(den, self.p).expect("nonzero tangent denominator");
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv = mod_inv(den, self.p).expect("nonzero chord denominator");
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    /// Add one base point `p1` to a slice of points `qs` using a single Montgomery batch inversion.
    pub fn batch_add_fixed(
        &self,
        p1: Point,
        qs: &[Point],
        out: &mut Vec<Point>,
        dens: &mut Vec<u64>,
        invs: &mut Vec<u64>,
        prefix: &mut Vec<u64>,
    ) {
        let n = qs.len();
        out.clear();
        out.resize(n, Point::Infinity);
        match p1 {
            Point::Infinity => {
                out.copy_from_slice(qs);
            }
            Point::Affine(x1, y1) => {
                dens.clear();
                dens.resize(n, 0);
                for (i, &q) in qs.iter().enumerate() {
                    if let Point::Affine(x2, y2) = q {
                        if x1 == x2 {
                            if mod_add(y1, y2, self.p) != 0 {
                                dens[i] = mod_add(y1, y1, self.p);
                            }
                        } else {
                            dens[i] = mod_sub(x2, x1, self.p);
                        }
                    }
                }
                batch_inv_mod(dens, self.p, invs, prefix);
                for (i, &q) in qs.iter().enumerate() {
                    match q {
                        Point::Infinity => out[i] = p1,
                        Point::Affine(x2, y2) => {
                            if x1 == x2 {
                                if mod_add(y1, y2, self.p) == 0 {
                                    out[i] = Point::Infinity;
                                } else {
                                    let num = mod_add(
                                        mod_mul(3, mod_mul(x1, x1, self.p), self.p),
                                        self.a,
                                        self.p,
                                    );
                                    let lam = mod_mul(num, invs[i], self.p);
                                    let x3 = mod_sub(
                                        mod_sub(mod_mul(lam, lam, self.p), x1, self.p),
                                        x2,
                                        self.p,
                                    );
                                    let y3 = mod_sub(
                                        mod_mul(lam, mod_sub(x1, x3, self.p), self.p),
                                        y1,
                                        self.p,
                                    );
                                    out[i] = Point::Affine(x3, y3);
                                }
                            } else {
                                let num = mod_sub(y2, y1, self.p);
                                let lam = mod_mul(num, invs[i], self.p);
                                let x3 = mod_sub(
                                    mod_sub(mod_mul(lam, lam, self.p), x1, self.p),
                                    x2,
                                    self.p,
                                );
                                let y3 = mod_sub(
                                    mod_mul(lam, mod_sub(x1, x3, self.p), self.p),
                                    y1,
                                    self.p,
                                );
                                out[i] = Point::Affine(x3, y3);
                            }
                        }
                    }
                }
            }
        }
    }

    #[must_use]
    pub fn mul(&self, mut k: u64, pt: Point) -> Point {
        let mut res = Point::Infinity;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                res = self.add(res, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        res
    }

    /// Build the symmetric binary-power Cayley generator list
    /// `S = {+[2^j]G, -[2^j]G : 0 <= j < m}` where `m = bit_len(order)`.
    #[must_use]
    pub fn pow2_cayley_generators(&self) -> (Vec<Point>, Vec<u64>) {
        let m = bit_len_u64(self.order) as usize;
        let mut pts = Vec::with_capacity(2 * m);
        let mut scalars = Vec::with_capacity(2 * m);
        let mut cur = self.gen;
        let mut sc = 1u64 % self.order;
        for _ in 0..m {
            pts.push(cur);
            scalars.push(sc);
            pts.push(self.neg(cur));
            scalars.push(self.order - sc);
            cur = self.add(cur, cur);
            sc = mod_add(sc, sc, self.order);
        }
        (pts, scalars)
    }
}

/// Generate a deterministic prime-order curve with `bit_len(order) == bits`,
/// non-anomalous (`order != p`), and non-Fermat order (`order - 1` not a power of 2)
/// so `{+/- 2^j mod order : 0 <= j < bits}` has exact cardinality `2 * bits`.
#[must_use]
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64, used_primes: &[u64]) -> Curve {
    assert!((7..=22).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        // Pick a fresh random prime p in [lo, hi] with p > 5.
        let mut p = lo + rng.gen_range(hi - lo + 1);
        p |= 1;
        while !is_prime_u64(p) || p <= 5 || used_primes.contains(&p) {
            p += 2;
            if p > hi {
                p = lo | 1;
            }
        }
        // Build exact Legendre symbol table in O(p).
        let mut leg = vec![-1i8; p as usize];
        leg[0] = 0;
        for y in 1..=(p / 2) {
            let sq = ((y as u128 * y as u128) % p as u128) as usize;
            leg[sq] = 1;
        }
        // Try deterministic random (a, b) curves over F_p.
        for _ in 0..48 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let disc = mod_add(
                mod_mul(4, mod_mul(a, mod_mul(a, a, p), p), p),
                mod_mul(27, mod_mul(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let mut sum: i64 = 0;
            for x in 0..p {
                let x2 = (x * x) % p;
                let x3 = (x2 * x) % p;
                let rhs = (x3 + (a * x) % p + b) % p;
                sum += leg[rhs as usize] as i64;
            }
            let order_i64 = (p as i64) + 1 + sum;
            if order_i64 <= 0 {
                continue;
            }
            let order = order_i64 as u64;
            if order == p
                || bit_len_u64(order) != bits
                || (order - 1).is_power_of_two()
                || !is_prime_u64(order)
            {
                continue;
            }
            // Find generator G of exact order `order`.
            let mut gen = Point::Infinity;
            for x in 1..p {
                let rhs = mod_add(
                    mod_add(mod_mul(x, mod_mul(x, x, p), p), mod_mul(a, x, p), p),
                    b,
                    p,
                );
                if rhs != 0 && leg[rhs as usize] == 1 {
                    if let Some(y) = sqrt_mod_p(rhs, p) {
                        gen = Point::Affine(x, y);
                        break;
                    }
                }
            }
            if gen == Point::Infinity {
                continue;
            }
            let curve = Curve {
                p,
                a,
                b,
                order,
                gen,
                bits,
            };
            if curve.is_on_curve(gen) && curve.mul(order, gen) == Point::Infinity {
                return curve;
            }
        }
    }
}

// ============================================================================
// Panel 1: 2D Torus Grid (Z/mZ)^2 A* Heuristic & Cheeger Bottleneck Control
// ============================================================================

#[inline]
#[must_use]
pub fn torus_manhattan(x1: usize, y1: usize, x2: usize, y2: usize, m: usize) -> usize {
    let dx = x1.abs_diff(x2);
    let dy = y1.abs_diff(y2);
    dx.min(m - dx) + dy.min(m - dy)
}

#[derive(Copy, Clone, Eq, PartialEq)]
struct TorusState {
    f: usize,
    h: usize,
    g: usize,
    idx: usize,
}

impl Ord for TorusState {
    fn cmp(&self, other: &Self) -> Ordering {
        // Min-heap on (f, h, idx) so smaller f and smaller h are popped first.
        other
            .f
            .cmp(&self.f)
            .then_with(|| other.h.cmp(&self.h))
            .then_with(|| other.idx.cmp(&self.idx))
    }
}

impl PartialOrd for TorusState {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Exact `A*` shortest path on 2D torus `(Z/mZ)^2` with exact toroidal Manhattan heuristic.
/// Returns `(dist_found, nodes_expanded)`.
#[must_use]
pub fn torus_astar(m: usize, sx: usize, sy: usize, tx: usize, ty: usize) -> (usize, usize) {
    let n = m * m;
    let start = sx * m + sy;
    let goal = tx * m + ty;
    let mut g_score = vec![usize::MAX; n];
    let mut closed = vec![false; n];
    let mut heap = BinaryHeap::new();
    let h0 = torus_manhattan(sx, sy, tx, ty, m);
    g_score[start] = 0;
    heap.push(TorusState {
        f: h0,
        h: h0,
        g: 0,
        idx: start,
    });
    let mut expanded = 0usize;
    while let Some(st) = heap.pop() {
        if closed[st.idx] {
            continue;
        }
        closed[st.idx] = true;
        expanded += 1;
        if st.idx == goal {
            return (st.g, expanded);
        }
        let ux = st.idx / m;
        let uy = st.idx % m;
        let nbs = [
            ((ux + 1) % m, uy),
            ((ux + m - 1) % m, uy),
            (ux, (uy + 1) % m),
            (ux, (uy + m - 1) % m),
        ];
        let ng = st.g + 1;
        for (vx, vy) in nbs {
            let v = vx * m + vy;
            if ng < g_score[v] {
                g_score[v] = ng;
                let vh = torus_manhattan(vx, vy, tx, ty, m);
                heap.push(TorusState {
                    f: ng + vh,
                    h: vh,
                    g: ng,
                    idx: v,
                });
            }
        }
    }
    (usize::MAX, expanded)
}

/// Unidirectional BFS on 2D torus `(Z/mZ)^2`. Returns `(dist_found, nodes_expanded)`.
#[must_use]
pub fn torus_bfs(m: usize, sx: usize, sy: usize, tx: usize, ty: usize) -> (usize, usize) {
    let n = m * m;
    let start = sx * m + sy;
    let goal = tx * m + ty;
    let mut dist = vec![usize::MAX; n];
    let mut q = VecDeque::new();
    dist[start] = 0;
    q.push_back(start);
    let mut expanded = 0usize;
    while let Some(u) = q.pop_front() {
        expanded += 1;
        if u == goal {
            return (dist[u], expanded);
        }
        let ux = u / m;
        let uy = u % m;
        let d_next = dist[u] + 1;
        let nbs = [
            ((ux + 1) % m) * m + uy,
            ((ux + m - 1) % m) * m + uy,
            ux * m + ((uy + 1) % m),
            ux * m + ((uy + m - 1) % m),
        ];
        for v in nbs {
            if dist[v] == usize::MAX {
                dist[v] = d_next;
                q.push_back(v);
            }
        }
    }
    (usize::MAX, expanded)
}

/// Spectral Fiedler bisection and exact Cheeger sweep cut on 4-regular 2D torus `(Z/mZ)^2`.
/// Returns `(lambda2, norm_gap, phi_cheeger_lb, phi_sweep, phi_cheeger_ub, eigvec_residual)`.
#[must_use]
pub fn torus_cheeger_sweep(m: usize) -> (f64, f64, f64, f64, f64, f64) {
    let n = m * m;
    let d = 4.0f64;
    let pi2 = 2.0 * std::f64::consts::PI;
    let lambda2 = 2.0 + 2.0 * (pi2 / m as f64).cos();
    let norm_gap = (d - lambda2) / d;
    let phi_lb = norm_gap / 2.0;
    let phi_ub = (2.0 * norm_gap).sqrt();

    // Fiedler eigenvector v(x, y) = cos(2 pi x / m) and verify exact eigen-equation A v = lambda2 v.
    let mut v = vec![0.0f64; n];
    for x in 0..m {
        let vx = (pi2 * x as f64 / m as f64).cos();
        for y in 0..m {
            v[x * m + y] = vx;
        }
    }
    let mut max_res = 0.0f64;
    for x in 0..m {
        let sum_nb = v[((x + 1) % m) * m] + v[((x + m - 1) % m) * m] + 2.0 * v[x * m];
        let res = (sum_nb - lambda2 * v[x * m]).abs();
        if res > max_res {
            max_res = res;
        }
    }

    // Sweep vertices sorted by descending v(x, y) (tie-broken by x then y).
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| {
        v[j].total_cmp(&v[i]).then_with(|| i.cmp(&j))
    });
    let mut in_s = vec![false; n];
    let mut cut = 0usize;
    let mut best_phi = f64::INFINITY;
    for (step, &u) in order.iter().take(n / 2).enumerate() {
        in_s[u] = true;
        let ux = u / m;
        let uy = u % m;
        let nbs = [
            ((ux + 1) % m) * m + uy,
            ((ux + m - 1) % m) * m + uy,
            ux * m + ((uy + 1) % m),
            ux * m + ((uy + m - 1) % m),
        ];
        for nb in nbs {
            if in_s[nb] {
                cut -= 1;
            } else {
                cut += 1;
            }
        }
        let phi = cut as f64 / (d * (step + 1) as f64);
        if phi < best_phi {
            best_phi = phi;
        }
    }
    (lambda2, norm_gap, phi_lb, best_phi, phi_ub, max_res)
}

// ============================================================================
// Panel 2: Exact Low-Diameter Cay(E(F_p), {+/- [2^j]G}) BFS & Bidir-BFS MITM
// ============================================================================

/// Exact diameter and distance array of `Cay(Z/NZ, {+/- 2^j mod N : 0 <= j < m})`.
#[must_use]
pub fn cayley_pow2_distances_zn(order: u64) -> (Vec<u8>, u8) {
    let n = order as usize;
    let m = bit_len_u64(order) as usize;
    let mut gens = Vec::with_capacity(2 * m);
    let mut g = 1usize % n;
    for _ in 0..m {
        gens.push(g);
        gens.push(n - g);
        g = (g * 2) % n;
    }
    let mut dist = vec![u8::MAX; n];
    let mut q = VecDeque::with_capacity(n);
    dist[0] = 0;
    q.push_back(0usize);
    let mut max_d = 0u8;
    while let Some(u) = q.pop_front() {
        let nd = dist[u] + 1;
        for &step in &gens {
            let mut v = u + step;
            if v >= n {
                v -= n;
            }
            if dist[v] == u8::MAX {
                dist[v] = nd;
                if nd > max_d {
                    max_d = nd;
                }
                q.push_back(v);
            }
        }
    }
    (dist, max_d)
}

/// Live unidirectional BFS directly on `E(F_p)` using `S = {+/- [2^j]G}` with batch inversion.
/// Returns `(recovered_k, nodes_visited, depth_found)`.
#[must_use]
pub fn ec_cayley_unidir_bfs(
    curve: &Curve,
    gens: &[Point],
    scalars: &[u64],
    target: Point,
) -> (Option<u64>, usize, u32) {
    let mut visited: HashMap<Point, (u64, u32)> = HashMap::with_capacity(curve.order as usize);
    let mut q = VecDeque::new();
    visited.insert(Point::Infinity, (0, 0));
    q.push_back(Point::Infinity);

    let mut nbs = Vec::with_capacity(gens.len());
    let mut dens = Vec::with_capacity(gens.len());
    let mut invs = Vec::with_capacity(gens.len());
    let mut prefix = Vec::with_capacity(gens.len());

    while let Some(u) = q.pop_front() {
        let (cu, du) = visited[&u];
        if u == target {
            return (Some(cu), visited.len(), du);
        }
        curve.batch_add_fixed(u, gens, &mut nbs, &mut dens, &mut invs, &mut prefix);
        for (i, &v) in nbs.iter().enumerate() {
            if !visited.contains_key(&v) {
                let cv = mod_add(cu, scalars[i], curve.order);
                let dv = du + 1;
                if v == target {
                    return (Some(cv), visited.len() + 1, dv);
                }
                visited.insert(v, (cv, dv));
                q.push_back(v);
            }
        }
    }
    (None, visited.len(), 0)
}

/// Live balanced split-basis bidirectional Cayley `MITM` on `Cay(E(F_p), S)`:
/// forward frontier spans the low half-basis `S_lo = {+[2^j]G : 0 <= j < m/2}` (`2^{m/2}` nodes)
/// while backward frontier steps from `Q` along the high half-basis `S_hi = {-[2^j]G : m/2 <= j < m}`.
/// Zero additive overlap achieves the exact AM-GM `Theta(sqrt(N))` time and `Theta(sqrt(N))` RAM bound.
#[must_use]
pub fn ec_cayley_split_mitm(curve: &Curve, target: Point) -> (Option<u64>, usize, usize) {
    if target == Point::Infinity {
        return (Some(0), 1, 48);
    }
    let m = bit_len_u64(curve.order);
    let m_lo = m / 2;
    let baby_count = 1usize << m_lo;
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(baby_count + 16);
    let mut cur = Point::Infinity;
    for lo in 0..(baby_count as u64) {
        if cur == target {
            return (Some(lo), (lo as usize) + 1, ((lo as usize) + 1) * 48);
        }
        baby.insert(cur, lo);
        cur = curve.add(cur, curve.gen);
    }
    let giant_step = curve.neg(cur); // -[2^{m_lo}]G
    let mut gamma = target;
    let max_hi = (curve.order / baby_count as u64) + 2;
    for hi in 0..=max_hi {
        if let Some(&lo) = baby.get(&gamma) {
            let k_rec = (hi * baby_count as u64 + lo) % curve.order;
            let total_nodes = baby.len() + (hi as usize) + 1;
            return (Some(k_rec), total_nodes, baby.len() * 48);
        }
        gamma = curve.add(gamma, giant_step);
    }
    (None, baby.len() + max_hi as usize, baby.len() * 48)
}

/// Live balanced bidirectional BFS (`MITM`) directly on `E(F_p)` using `S = {+/- [2^j]G}`.
/// Expands one BFS node from whichever frontier has fewer visited vertices and stops at first meeting.
/// Returns `(recovered_k, total_visited_nodes, peak_ram_bytes)`.
#[must_use]
pub fn ec_cayley_bidir_bfs_mitm(
    curve: &Curve,
    gens: &[Point],
    scalars: &[u64],
    target: Point,
) -> (Option<u64>, usize, usize) {
    if target == Point::Infinity {
        return (Some(0), 1, 64);
    }
    let cap = (2.0 * (curve.order as f64).sqrt()).ceil() as usize + 64;
    let mut fwd_map: HashMap<Point, u64> = HashMap::with_capacity(cap);
    let mut bwd_map: HashMap<Point, u64> = HashMap::with_capacity(cap);
    let mut fwd_q = VecDeque::new();
    let mut bwd_q = VecDeque::new();

    fwd_map.insert(Point::Infinity, 0);
    fwd_q.push_back(Point::Infinity);
    bwd_map.insert(target, 0);
    bwd_q.push_back(target);

    let mut nbs = Vec::with_capacity(gens.len());
    let mut dens = Vec::with_capacity(gens.len());
    let mut invs = Vec::with_capacity(gens.len());
    let mut prefix = Vec::with_capacity(gens.len());

    while !fwd_q.is_empty() && !bwd_q.is_empty() {
        let expand_fwd = fwd_map.len() <= bwd_map.len();
        if expand_fwd {
            let u = fwd_q.pop_front().expect("non-empty fwd_q");
            let cu = fwd_map[&u];
            curve.batch_add_fixed(u, gens, &mut nbs, &mut dens, &mut invs, &mut prefix);
            for (i, &v) in nbs.iter().enumerate() {
                let cv = mod_add(cu, scalars[i], curve.order);
                if let Some(&cb) = bwd_map.get(&v) {
                    // v == [cv]G == target + [cb]G  =>  target = [cv - cb]G
                    let k_rec = mod_sub(cv, cb, curve.order);
                    let total_nodes = fwd_map.len() + bwd_map.len();
                    // Each entry stores Point (24 B) + scalar (8 B) + hash overhead (~16 B) = 48 B.
                    return (Some(k_rec), total_nodes, total_nodes * 48);
                }
                if let std::collections::hash_map::Entry::Vacant(e) = fwd_map.entry(v) {
                    e.insert(cv);
                    fwd_q.push_back(v);
                }
            }
        } else {
            let u = bwd_q.pop_front().expect("non-empty bwd_q");
            let cu = bwd_map[&u];
            curve.batch_add_fixed(u, gens, &mut nbs, &mut dens, &mut invs, &mut prefix);
            for (i, &v) in nbs.iter().enumerate() {
                let cv = mod_add(cu, scalars[i], curve.order);
                if let Some(&cf) = fwd_map.get(&v) {
                    let k_rec = mod_sub(cf, cv, curve.order);
                    let total_nodes = fwd_map.len() + bwd_map.len();
                    return (Some(k_rec), total_nodes, total_nodes * 48);
                }
                if let std::collections::hash_map::Entry::Vacant(e) = bwd_map.entry(v) {
                    e.insert(cv);
                    bwd_q.push_back(v);
                }
            }
        }
    }
    let total_nodes = fwd_map.len() + bwd_map.len();
    (None, total_nodes, total_nodes * 48)
}

// ============================================================================
// Panel 3A: Exact Cayley Character Spectrum & Fiedler Sweep-Cut Conductance
// ============================================================================

#[derive(Clone, Debug)]
pub struct CayleySpectrumResult {
    pub degree: usize,
    pub best_r: usize,
    pub lambda2: f64,
    pub norm_gap: f64,
    pub phi_cheeger_lb: f64,
    pub phi_sweep: f64,
    pub phi_cheeger_ub: f64,
    pub h_sweep: f64,
    pub eigvec_residual: f64,
}

/// Exact spectral gap, eigenvector residual, Cheeger bounds, and Fiedler sweep-cut
/// conductance for a symmetric Cayley graph `Cay(Z/NZ, +/- pos_gens)`.
#[must_use]
pub fn cayley_exact_spectrum_and_sweep(order: usize, pos_gens: &[usize]) -> CayleySpectrumResult {
    let m = pos_gens.len();
    let d = 2 * m;
    let d_f = d as f64;
    let n_f = order as f64;
    let pi2 = 2.0 * std::f64::consts::PI;

    let mut best_r = 1usize;
    let mut best_lam = f64::NEG_INFINITY;
    // Symmetry: lambda_r == lambda_{N - r}, so check 1 ..= (order - 1) / 2.
    for r in 1..=(order / 2) {
        let mut s = 0.0f64;
        for &g in pos_gens {
            let rg = (r * g) % order;
            s += (pi2 * rg as f64 / n_f).cos();
        }
        let lam = 2.0 * s;
        if lam > best_lam {
            best_lam = lam;
            best_r = r;
        }
    }

    let norm_gap = (d_f - best_lam) / d_f;
    let phi_lb = norm_gap / 2.0;
    let phi_ub = (2.0 * norm_gap).sqrt();

    // Real Fiedler eigenvectors v_cos(k) = cos(2 pi r* k / N) and v_sin(k) = sin(2 pi r* k / N).
    let mut v_cos = vec![0.0f64; order];
    let mut v_sin = vec![0.0f64; order];
    for k in 0..order {
        let ang = pi2 * ((best_r * k) % order) as f64 / n_f;
        v_cos[k] = ang.cos();
        v_sin[k] = ang.sin();
    }

    // Verify exact eigenvector residual ||A v_cos - lambda2 v_cos||_inf.
    let mut max_res = 0.0f64;
    for u in 0..order {
        let mut sum_nb = 0.0f64;
        for &g in pos_gens {
            let v1 = if u + g < order { u + g } else { u + g - order };
            let v2 = if u >= g { u - g } else { u + order - g };
            sum_nb += v_cos[v1] + v_cos[v2];
        }
        let res = (sum_nb - best_lam * v_cos[u]).abs();
        if res > max_res {
            max_res = res;
        }
    }

    // Fiedler sweep cut over both cos and sin Fiedler vectors; keep exact minimum conductance.
    let mut best_phi = f64::INFINITY;
    for vec_f in [&v_cos, &v_sin] {
        let mut order_idx: Vec<usize> = (0..order).collect();
        order_idx.sort_by(|&i, &j| vec_f[j].total_cmp(&vec_f[i]).then_with(|| i.cmp(&j)));
        let mut in_s = vec![false; order];
        let mut cut = 0usize;
        for (step, &u) in order_idx.iter().take(order / 2).enumerate() {
            in_s[u] = true;
            for &g in pos_gens {
                let v1 = if u + g < order { u + g } else { u + g - order };
                let v2 = if u >= g { u - g } else { u + order - g };
                if in_s[v1] {
                    cut -= 1;
                } else {
                    cut += 1;
                }
                if in_s[v2] {
                    cut -= 1;
                } else {
                    cut += 1;
                }
            }
            let phi = cut as f64 / (d_f * (step + 1) as f64);
            if phi < best_phi {
                best_phi = phi;
            }
        }
    }

    CayleySpectrumResult {
        degree: d,
        best_r,
        lambda2: best_lam,
        norm_gap,
        phi_cheeger_lb: phi_lb,
        phi_sweep: best_phi,
        phi_cheeger_ub: phi_ub,
        h_sweep: d_f * best_phi,
        eigvec_residual: max_res,
    }
}

// ============================================================================
// Panel 3B: Exact NAF Weight, Metric Heuristics, Correlation, AUC, & MI_bc
// ============================================================================

/// Exact Non-Adjacent Form (NAF) Hamming weight of a nonnegative integer `k`.
#[must_use]
pub fn naf_weight_u64(mut k: u64) -> u32 {
    let mut w = 0u32;
    while k > 0 {
        if (k & 1) == 1 {
            w += 1;
            let z = 2i64 - (k & 3) as i64; // +1 if k%4==1, -1 if k%4==3
            if z > 0 {
                k -= 1;
            } else {
                k += 1;
            }
        }
        k >>= 1;
    }
    w
}

/// Circular modular distance `min(|a - b|, p - |a - b|) / p`.
#[inline]
#[must_use]
pub fn circ_mod_dist(a: u64, b: u64, p: u64) -> f64 {
    let d = a.abs_diff(b);
    d.min(p - d) as f64 / p as f64
}

/// Extract `(x, y)` coordinates of an affine point (returns `(0, 0)` for `Infinity`).
#[inline]
#[must_use]
pub fn point_xy(pt: Point) -> (u64, u64) {
    match pt {
        Point::Infinity => (0, 0),
        Point::Affine(x, y) => (x, y),
    }
}

/// Pearson correlation coefficient `r(xs, ys)`.
#[must_use]
pub fn pearson_r(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len();
    if n < 2 || ys.len() != n {
        return 0.0;
    }
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut num = 0.0f64;
    let mut vx = 0.0f64;
    let mut vy = 0.0f64;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        num += dx * dy;
        vx += dx * dx;
        vy += dy * dy;
    }
    let den = (vx * vy).sqrt();
    if den <= 1e-18 {
        0.0
    } else {
        num / den
    }
}

/// Exact ROC AUC with mid-rank tie handling for binary labels (`true` = positive).
#[must_use]
pub fn roc_auc(scores: &[f64], labels: &[bool]) -> f64 {
    let n = scores.len();
    if n == 0 || labels.len() != n {
        return 0.5;
    }
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&i, &j| scores[i].total_cmp(&scores[j]));
    let mut n_pos = 0usize;
    let mut n_neg = 0usize;
    for &l in labels {
        if l {
            n_pos += 1;
        } else {
            n_neg += 1;
        }
    }
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && (scores[idx[j]] - scores[idx[i]]).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for &k in &idx[i..j] {
            if labels[k] {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - (n_pos * (n_pos + 1)) as f64 / 2.0;
    u / (n_pos as f64 * n_neg as f64)
}

/// Miller-Madow bias-corrected mutual information (in bits) between quantile-binned `scores`
/// (`num_bins` bins) and binary `labels`.
#[must_use]
pub fn mi_bc_binary_bits(scores: &[f64], labels: &[bool], num_bins: usize) -> f64 {
    let n = scores.len();
    if n < 2 || labels.len() != n || num_bins < 2 {
        return 0.0;
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| scores[i].total_cmp(&scores[j]));
    let mut counts = vec![[0usize; 2]; num_bins];
    let mut bin_tot = vec![0usize; num_bins];
    let mut lbl_tot = [0usize; 2];
    for (rank, &idx) in order.iter().enumerate() {
        let b = (rank * num_bins) / n;
        let y = usize::from(labels[idx]);
        counts[b][y] += 1;
        bin_tot[b] += 1;
        lbl_tot[y] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0f64;
    let mut nonzero_cells = 0usize;
    let mut nonzero_bins = 0usize;
    let mut nonzero_lbls = 0usize;
    for &c in &lbl_tot {
        if c > 0 {
            nonzero_lbls += 1;
        }
    }
    for b in 0..num_bins {
        if bin_tot[b] > 0 {
            nonzero_bins += 1;
        }
        for y in 0..2 {
            let c = counts[b][y];
            if c > 0 {
                nonzero_cells += 1;
                let pxy = c as f64 / nf;
                let px = bin_tot[b] as f64 / nf;
                let py = lbl_tot[y] as f64 / nf;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    // Miller-Madow correction: (K_xy - K_x - K_y + 1) / (2 * N * ln 2).
    let dof = nonzero_cells as isize - nonzero_bins as isize - nonzero_lbls as isize + 1;
    let corr = if dof > 0 {
        dof as f64 / (2.0 * nf * std::f64::consts::LN_2)
    } else {
        0.0
    };
    (mi - corr).max(0.0)
}

// ============================================================================
// Panel 3C: Live Cold A* Coordinate-Heuristic & 16-Landmark ALT Probes
// ============================================================================

#[derive(Copy, Clone)]
struct EcAstarEntry {
    f: f64,
    h: f64,
    g: u32,
    pt: Point,
}

impl PartialEq for EcAstarEntry {
    fn eq(&self, other: &Self) -> bool {
        self.f.to_bits() == other.f.to_bits()
            && self.h.to_bits() == other.h.to_bits()
            && self.pt == other.pt
    }
}

impl Eq for EcAstarEntry {}

impl Ord for EcAstarEntry {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .f
            .total_cmp(&self.f)
            .then_with(|| other.h.total_cmp(&self.h))
            .then_with(|| self.g.cmp(&other.g))
    }
}

impl PartialOrd for EcAstarEntry {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

#[derive(Clone, Debug)]
pub struct EcAstarOutcome {
    pub solved: bool,
    pub recovered_k: Option<u64>,
    pub popped_nodes: usize,
    pub ec_group_ops: usize,
}

/// Live best-first `A*` search on `Cay(E(F_p), S)` with Montgomery batch inversion,
/// goal test on pop from OPEN, capped at `max_popped` node expansions.
#[must_use]
pub fn ec_cayley_astar_probe<F>(
    curve: &Curve,
    gens: &[Point],
    scalars: &[u64],
    target: Point,
    max_popped: usize,
    heuristic: F,
) -> EcAstarOutcome
where
    F: Fn(Point) -> f64,
{
    let cap = max_popped.min(curve.order as usize);
    let mut g_map: HashMap<Point, (u32, u64)> = HashMap::with_capacity(cap.min(65_536));
    let mut closed: HashMap<Point, u64> = HashMap::with_capacity(cap.min(65_536));
    let mut heap = BinaryHeap::new();

    let h0 = heuristic(Point::Infinity);
    g_map.insert(Point::Infinity, (0, 0));
    heap.push(EcAstarEntry {
        f: h0,
        h: h0,
        g: 0,
        pt: Point::Infinity,
    });

    let mut nbs = Vec::with_capacity(gens.len());
    let mut dens = Vec::with_capacity(gens.len());
    let mut invs = Vec::with_capacity(gens.len());
    let mut prefix = Vec::with_capacity(gens.len());
    let mut popped = 0usize;
    let mut ec_ops = 0usize;

    while let Some(st) = heap.pop() {
        if closed.contains_key(&st.pt) {
            continue;
        }
        let (gu, cu) = g_map[&st.pt];
        closed.insert(st.pt, cu);
        popped += 1;
        if st.pt == target {
            return EcAstarOutcome {
                solved: true,
                recovered_k: Some(cu),
                popped_nodes: popped,
                ec_group_ops: ec_ops,
            };
        }
        if popped >= max_popped {
            break;
        }
        curve.batch_add_fixed(st.pt, gens, &mut nbs, &mut dens, &mut invs, &mut prefix);
        ec_ops += gens.len();
        let ng = gu + 1;
        for (i, &v) in nbs.iter().enumerate() {
            if closed.contains_key(&v) {
                continue;
            }
            let better = match g_map.get(&v) {
                Some(&(old_g, _)) => ng < old_g,
                None => true,
            };
            if better {
                let cv = mod_add(cu, scalars[i], curve.order);
                g_map.insert(v, (ng, cv));
                let hv = heuristic(v);
                heap.push(EcAstarEntry {
                    f: ng as f64 + hv,
                    h: hv,
                    g: ng,
                    pt: v,
                });
            }
        }
    }

    EcAstarOutcome {
        solved: false,
        recovered_k: None,
        popped_nodes: popped,
        ec_group_ops: ec_ops,
    }
}

// ============================================================================
// Panel 4: W = 16 Cycle-Free Negation-Map Pollard Rho (O(1) RAM via Brent)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub ec_ops: usize,
    pub restarts: usize,
    pub ram_bytes: usize,
}

#[inline]
fn canon_neg(curve: &Curve, pt: Point, a: u64, b: u64) -> (Point, u64, u64) {
    match pt {
        Point::Infinity => (Point::Infinity, a, b),
        Point::Affine(x, y) => {
            if y > curve.p - y {
                let na = if a == 0 { 0 } else { curve.order - a };
                let nb = if b == 0 { 0 } else { curve.order - b };
                (Point::Affine(x, curve.p - y), na, nb)
            } else {
                (pt, a, b)
            }
        }
    }
}

#[inline]
fn walk_partition(pt: Point, salt: u64, width: usize) -> usize {
    match pt {
        Point::Infinity => 0,
        Point::Affine(x, _) => {
            let mut z = x.wrapping_add(salt).wrapping_mul(0x9E37_79B9_7F4A_7C15);
            z ^= z >> 30;
            z = z.wrapping_mul(0xBF58_476D_1CE4_E5B9);
            (z ^ (z >> 27)) as usize % width
        }
    }
}

/// `W = 16` negation-map Pollard rho with Brent cycle detection (`O(1)` RAM)
/// and deterministic 1-step fruitless-2-cycle avoidance.
#[must_use]
pub fn pollard_rho_w16_neg(curve: &Curve, target: Point, width: usize, seed: u64) -> RhoResult {
    assert_eq!(width, 16);
    let mut rng = SplitMix64::new(seed);
    let mut total_ops = 0usize;
    // Constant RAM footprint: 16 jump triples (Point 24B + 2*u64 = 40B -> 640B) + 2 Brent states (80B) = 720B.
    let ram_bytes = width * 40 + 80;

    for restart in 0..32usize {
        let salt = rng.next_u64();
        let mut jump_pts = [Point::Infinity; 16];
        let mut jump_a = [0u64; 16];
        let mut jump_b = [0u64; 16];
        for i in 0..16 {
            let aj = 1 + rng.gen_range(curve.order - 1);
            let bj = 1 + rng.gen_range(curve.order - 1);
            let pt = curve.add(curve.mul(aj, curve.gen), curve.mul(bj, target));
            jump_pts[i] = pt;
            jump_a[i] = aj;
            jump_b[i] = bj;
        }

        let step = |pt: Point, a: u64, b: u64, ops: &mut usize| -> (Point, u64, u64) {
            let idx = walk_partition(pt, salt, 16);
            *ops += 1;
            let raw = curve.add(pt, jump_pts[idx]);
            let na = mod_add(a, jump_a[idx], curve.order);
            let nb = mod_add(b, jump_b[idx], curve.order);
            let (c1, ca1, cb1) = canon_neg(curve, raw, na, nb);
            // Memoryless 2-cycle detection: if c1 maps straight back to pt, step with (idx+1)%16.
            let idx2 = walk_partition(c1, salt, 16);
            if idx2 == idx {
                let raw2 = curve.add(c1, jump_pts[idx2]);
                let (c2, _, _) = canon_neg(curve, raw2, 0, 0);
                if c2 == pt {
                    let alt = (idx + 1) & 15;
                    *ops += 1;
                    let raw_alt = curve.add(pt, jump_pts[alt]);
                    let na2 = mod_add(a, jump_a[alt], curve.order);
                    let nb2 = mod_add(b, jump_b[alt], curve.order);
                    return canon_neg(curve, raw_alt, na2, nb2);
                }
            }
            (c1, ca1, cb1)
        };

        let a0 = 1 + rng.gen_range(curve.order - 1);
        let b0 = 1 + rng.gen_range(curve.order - 1);
        let p0 = curve.add(curve.mul(a0, curve.gen), curve.mul(b0, target));
        let (mut tort_p, mut tort_a, mut tort_b) = canon_neg(curve, p0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) = step(tort_p, tort_a, tort_b, &mut total_ops);

        let mut power = 1usize;
        let mut lam = 1usize;
        let max_steps = (16.0 * (curve.order as f64).sqrt()).ceil() as usize + 512;
        let mut steps = 0usize;
        let mut collided = false;
        while steps < max_steps {
            if tort_p == hare_p {
                collided = true;
                break;
            }
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power *= 2;
                lam = 0;
            }
            let (np, na, nb) = step(hare_p, hare_a, hare_b, &mut total_ops);
            hare_p = np;
            hare_a = na;
            hare_b = nb;
            lam += 1;
            steps += 1;
        }
        if collided {
            // Since tort_p == hare_p (already canonical), either [tort_a]G + [tort_b]Q == [hare_a]G + [hare_b]Q.
            let db = mod_sub(hare_b, tort_b, curve.order);
            if db != 0 {
                let da = mod_sub(tort_a, hare_a, curve.order);
                if let Some(inv_db) = mod_inv(db, curve.order) {
                    let k_rec = mod_mul(da, inv_db, curve.order);
                    if curve.mul(k_rec, curve.gen) == target {
                        return RhoResult {
                            recovered_k: k_rec,
                            verified: true,
                            ec_ops: total_ops,
                            restarts: restart,
                            ram_bytes,
                        };
                    }
                }
            }
        }
    }
    RhoResult {
        recovered_k: 0,
        verified: false,
        ec_ops: total_ops,
        restarts: 32,
        ram_bytes,
    }
}

/// Ordinary Least Squares slope of `ys` against `xs`.
#[must_use]
pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len();
    if n < 2 || ys.len() != n {
        return 0.0;
    }
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut num = 0.0f64;
    let mut den = 0.0f64;
    for i in 0..n {
        let dx = xs[i] - mx;
        num += dx * (ys[i] - my);
        den += dx * dx;
    }
    if den.abs() <= 1e-18 {
        0.0
    } else {
        num / den
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_torus_astar_and_cheeger_exact() {
        for &m in &[16usize, 32, 64] {
            let (d_a, exp_a) = torus_astar(m, 0, 0, m / 2, m / 3);
            let (d_b, exp_b) = torus_bfs(m, 0, 0, m / 2, m / 3);
            let d_true = torus_manhattan(0, 0, m / 2, m / 3, m);
            assert_eq!(d_a, d_true);
            assert_eq!(d_b, d_true);
            assert_eq!(exp_a, d_true + 1);
            assert!(exp_b > exp_a);

            let (_l2, _gap, phi_lb, phi_sw, phi_ub, res) = torus_cheeger_sweep(m);
            assert!(res < 1e-12);
            assert!((phi_sw - 1.0 / m as f64).abs() < 1e-12);
            assert!(phi_lb <= phi_sw + 1e-12);
            assert!(phi_sw <= phi_ub + 1e-12);
        }
    }

    #[test]
    fn test_curve_batch_add_and_bidir_bfs_and_rho() {
        let mut rng = SplitMix64::new(42);
        let curve = generate_prime_order_curve(10, &mut rng, &[]);
        assert!(is_prime_u64(curve.order));
        assert_eq!(bit_len_u64(curve.order), 10);
        let (gens, scalars) = curve.pow2_cayley_generators();
        assert_eq!(gens.len(), 20);

        // Verify batch_add_fixed matches point-by-point add.
        let p0 = curve.mul(137, curve.gen);
        let mut out = Vec::new();
        let mut dens = Vec::new();
        let mut invs = Vec::new();
        let mut pref = Vec::new();
        curve.batch_add_fixed(p0, &gens, &mut out, &mut dens, &mut invs, &mut pref);
        for (i, &g) in gens.iter().enumerate() {
            assert_eq!(out[i], curve.add(p0, g));
        }

        // Exact diameter <= ceil(log2 N)/2 + 1.
        let (dists, diam) = cayley_pow2_distances_zn(curve.order);
        assert!(diam <= 6);
        for k in 1..curve.order {
            let signed = k.min(curve.order - k);
            assert!(dists[k as usize] as u32 <= naf_weight_u64(signed));
        }

        // Bidirectional BFS MITM exact recovery.
        let k_secret = 313 % curve.order;
        let q = curve.mul(k_secret, curve.gen);
        let (k_u, _, _) = ec_cayley_unidir_bfs(&curve, &gens, &scalars, q);
        let (k_b, _, _) = ec_cayley_bidir_bfs_mitm(&curve, &gens, &scalars, q);
        let (k_s, _, _) = ec_cayley_split_mitm(&curve, q);
        assert_eq!(k_u, Some(k_secret));
        assert_eq!(k_b, Some(k_secret));
        assert_eq!(k_s, Some(k_secret));

        // Pollard rho exact recovery.
        let rho = pollard_rho_w16_neg(&curve, q, 16, 999);
        assert!(rho.verified);
        assert_eq!(rho.recovered_k, k_secret);
    }

    #[test]
    fn test_cayley_spectrum_cheeger() {
        let n = 509usize;
        let m = bit_len_u64(n as u64) as usize;
        let pos: Vec<usize> = (0..m).map(|j| (1usize << j) % n).collect();
        let sp = cayley_exact_spectrum_and_sweep(n, &pos);
        assert!(sp.eigvec_residual < 1e-11);
        assert!(sp.phi_cheeger_lb <= sp.phi_sweep + 1e-12);
        assert!(sp.phi_sweep <= sp.phi_cheeger_ub + 1e-12);
        assert!(sp.phi_sweep > 0.20);
        assert!(sp.h_sweep >= 3.9);
    }

    #[test]
    fn test_stats_helpers() {
        let xs = vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
        let ys = vec![2.0, 4.0, 6.0, 8.0, 10.0, 12.0];
        assert!((pearson_r(&xs, &ys) - 1.0).abs() < 1e-12);
        assert!((ols_slope(&xs, &ys) - 2.0).abs() < 1e-12);
        let labels = vec![false, false, false, true, true, true];
        assert!((roc_auc(&xs, &labels) - 1.0).abs() < 1e-12);
        assert!(mi_bc_binary_bits(&xs, &labels, 2) > 0.5);
    }
}
