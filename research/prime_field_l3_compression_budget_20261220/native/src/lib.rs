#![forbid(unsafe_code)]

use std::collections::{BTreeMap, HashMap, HashSet};

/// Cost counters recorded in the same binary for group and field operations.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct OpCounters {
    pub group_adds: u64,
    pub field_muls: u64,
    pub field_invs: u64,
}

impl OpCounters {
    pub fn add_assign(&mut self, other: OpCounters) {
        self.group_adds += other.group_adds;
        self.field_muls += other.field_muls;
        self.field_invs += other.field_invs;
    }
}

/// Affine point or point at infinity on E: y^2 = x^3 + a*x + b over F_p.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Debug, Clone, Copy)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a as u128 + b as u128;
    (s % p as u128) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64, ops: &mut OpCounters) -> u64 {
    ops.field_muls += 1;
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
pub fn mod_pow(mut base: u64, mut exp: u64, p: u64, ops: &mut OpCounters) -> u64 {
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, p, ops);
        }
        base = mod_mul(base, base, p, ops);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, p: u64, ops: &mut OpCounters) -> u64 {
    assert!(!a.is_multiple_of(p), "mod_inv of zero");
    ops.field_invs += 1;
    let mut t = 0i128;
    let mut new_t = 1i128;
    let mut r = p as i128;
    let mut new_r = (a % p) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "modulus not prime or not coprime");
    if t < 0 {
        t += p as i128;
    }
    t as u64
}

/// Tonelli-Shanks square root mod odd prime p. Returns None if non-residue.
pub fn mod_sqrt(n: u64, p: u64, ops: &mut OpCounters) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if mod_pow(n, (p - 1) / 2, p, ops) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = mod_pow(n, (p + 1) / 4, p, ops);
        return Some(r);
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p, ops) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p, ops);
    let mut t = mod_pow(n, q, p, ops);
    let mut r = mod_pow(n, q.div_ceil(2), p, ops);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mod_mul(t, t, p, ops);
        while t2 != 1 {
            t2 = mod_mul(t2, t2, p, ops);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p, ops);
        m = i;
        c = mod_mul(b, b, p, ops);
        t = mod_mul(t, c, p, ops);
        r = mod_mul(r, b, p, ops);
    }
    Some(r)
}

/// Deterministic primality test for u64 (trial division + deterministic Miller-Rabin).
pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &d in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == d {
            return true;
        }
        if n.is_multiple_of(d) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    let mut dummy = OpCounters::default();
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n, &mut dummy);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul(x, x, n, &mut dummy);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

/// Legendre symbol (a | p) for odd prime p, returning -1, 0, or 1.
pub fn legendre(a: u64, p: u64, ops: &mut OpCounters) -> i64 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let ls = mod_pow(a, (p - 1) / 2, p, ops);
    if ls == 1 {
        1
    } else {
        -1
    }
}

/// Exact point count #E(F_p) for y^2 = x^3 + a*x + b.
pub fn curve_order(p: u64, a: u64, b: u64) -> u64 {
    let mut ops = OpCounters::default();
    let mut count = 1i64; // point at infinity
    for x in 0..p {
        let x2 = mod_mul(x, x, p, &mut ops);
        let x3 = mod_mul(x2, x, p, &mut ops);
        let ax = mod_mul(a, x, p, &mut ops);
        let rhs = mod_add(mod_add(x3, ax, p), b, p);
        count += 1 + legendre(rhs, p, &mut ops);
    }
    count as u64
}

/// Find the first `count` ordinary prime-order curves y^2 = x^3 + 3x + b over F_p
/// with nonsingular discriminant, j != 0, 1728, prime order r, and r != p.
pub fn find_ordinary_prime_curves(p: u64, count: usize) -> Vec<Curve> {
    assert!(p > 3 && is_prime(p));
    let a = 3u64 % p;
    let mut curves = Vec::new();
    let mut ops = OpCounters::default();
    for b in 1..p {
        // Discriminant check: 4*a^3 + 27*b^2 != 0 mod p
        let a3 = mod_mul(mod_mul(a, a, p, &mut ops), a, p, &mut ops);
        let term1 = mod_mul(4, a3, p, &mut ops);
        let b2 = mod_mul(b, b, p, &mut ops);
        let term2 = mod_mul(27, b2, p, &mut ops);
        let disc = mod_add(term1, term2, p);
        if disc == 0 {
            continue;
        }
        // j = 1728 * (4*a^3) / (4*a^3 + 27*b^2); since a=3 != 0 and b != 0, j != 0, 1728
        let j = mod_mul(mod_mul(1728 % p, term1, p, &mut ops), mod_inv(disc, p, &mut ops), p, &mut ops);
        if j == 0 || j == (1728 % p) {
            continue;
        }
        let r = curve_order(p, a, b);
        if r != p && is_prime(r) {
            curves.push(Curve { p, a, b, order: r });
            if curves.len() == count {
                break;
            }
        }
    }
    curves
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let mut ops = OpCounters::default();
                let lhs = mod_mul(y, y, self.p, &mut ops);
                let x2 = mod_mul(x, x, self.p, &mut ops);
                let x3 = mod_mul(x2, x, self.p, &mut ops);
                let ax = mod_mul(self.a, x, self.p, &mut ops);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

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

    pub fn add(&self, p1: Point, p2: Point, ops: &mut OpCounters) -> Point {
        ops.group_adds += 1;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 != y2 || y1 == 0 {
                        return Point::Inf;
                    }
                    // Point doubling
                    let x1_2 = mod_mul(x1, x1, self.p, ops);
                    let num = mod_add(mod_mul(3, x1_2, self.p, ops), self.a, self.p);
                    let den = mod_add(y1, y1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p, ops), self.p, ops);
                    let lam2 = mod_mul(lam, lam, self.p, ops);
                    let x3 = mod_sub(mod_sub(lam2, x1, self.p), x1, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p, ops), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p, ops), self.p, ops);
                    let lam2 = mod_mul(lam, lam, self.p, ops);
                    let x3 = mod_sub(mod_sub(lam2, x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p, ops), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    /// Enumerate all points of E(F_p) in canonical order: Inf first, then increasing x, smaller y first.
    pub fn all_points(&self) -> Vec<Point> {
        let mut ops = OpCounters::default();
        let mut pts = Vec::with_capacity(self.order as usize);
        pts.push(Point::Inf);
        for x in 0..self.p {
            let x2 = mod_mul(x, x, self.p, &mut ops);
            let x3 = mod_mul(x2, x, self.p, &mut ops);
            let ax = mod_mul(self.a, x, self.p, &mut ops);
            let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
            if let Some(y) = mod_sqrt(rhs, self.p, &mut ops) {
                if y == 0 {
                    pts.push(Point::Affine(x, 0));
                } else {
                    let y_lo = y.min(self.p - y);
                    let y_hi = self.p - y_lo;
                    pts.push(Point::Affine(x, y_lo));
                    pts.push(Point::Affine(x, y_hi));
                }
            }
        }
        assert_eq!(pts.len() as u64, self.order, "all_points length mismatch");
        pts
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FactorBaseKind {
    Asym,
    Sym,
}

impl FactorBaseKind {
    pub fn as_str(&self) -> &'static str {
        match self {
            FactorBaseKind::Asym => "asym",
            FactorBaseKind::Sym => "sym",
        }
    }
}

/// Compute target factor base size B = ceil(r^{1/m}), adjusted to even for Sym.
pub fn factor_base_size(order: u64, m: usize, kind: FactorBaseKind) -> usize {
    let base = (order as f64).powf(1.0 / (m as f64)).ceil() as usize;
    match kind {
        FactorBaseKind::Asym => base,
        FactorBaseKind::Sym => 2 * base.div_ceil(2),
    }
}

/// Build the small-x factor base V of target size B.
pub fn build_factor_base(curve: &Curve, target_b: usize, kind: FactorBaseKind) -> Vec<Point> {
    let mut ops = OpCounters::default();
    let mut fb = Vec::with_capacity(target_b);
    for x in 0..curve.p {
        if fb.len() >= target_b {
            break;
        }
        let x2 = mod_mul(x, x, curve.p, &mut ops);
        let x3 = mod_mul(x2, x, curve.p, &mut ops);
        let ax = mod_mul(curve.a, x, curve.p, &mut ops);
        let rhs = mod_add(mod_add(x3, ax, curve.p), curve.b, curve.p);
        if let Some(y) = mod_sqrt(rhs, curve.p, &mut ops) {
            if y == 0 {
                // Prime-order odd curves have no 2-torsion points, but guard anyway.
                continue;
            }
            let y_lo = y.min(curve.p - y);
            let y_hi = curve.p - y_lo;
            match kind {
                FactorBaseKind::Asym => {
                    fb.push(Point::Affine(x, y_lo));
                }
                FactorBaseKind::Sym => {
                    fb.push(Point::Affine(x, y_lo));
                    if fb.len() < target_b {
                        fb.push(Point::Affine(x, y_hi));
                    }
                }
            }
        }
    }
    assert_eq!(fb.len(), target_b, "could not fill factor base");
    fb
}

#[derive(Debug, Clone)]
pub struct SmoothSetSummary {
    pub m: usize,
    pub fb_size: usize,
    pub ordered_tuples: u64,
    pub distinct_ordered_tuples: u64,
    pub smooth_map: HashMap<Point, u64>,
    pub smooth_dist_map: HashMap<Point, u64>,
    pub ops: OpCounters,
}

/// Exact enumeration of S_m (m in {3, 4}) via unordered multisets with exact multinomial weights.
pub fn enumerate_smooth_set(curve: &Curve, fb: &[Point], m: usize) -> SmoothSetSummary {
    assert!(m == 3 || m == 4, "only m in {{3, 4}} supported");
    let b = fb.len();
    let mut ops = OpCounters::default();
    let mut smooth_map: HashMap<Point, u64> = HashMap::new();
    let mut smooth_dist_map: HashMap<Point, u64> = HashMap::new();

    if m == 3 {
        for i in 0..b {
            for j in i..b {
                let s2 = curve.add(fb[i], fb[j], &mut ops);
                for (k, &pk) in fb.iter().enumerate().skip(j) {
                    let s3 = curve.add(s2, pk, &mut ops);
                    let weight: u64 = if i == j && j == k {
                        1
                    } else if i == j || j == k {
                        3
                    } else {
                        6
                    };
                    *smooth_map.entry(s3).or_insert(0) += weight;
                    if i < j && j < k {
                        *smooth_dist_map.entry(s3).or_insert(0) += 6;
                    }
                }
            }
        }
        let ordered_tuples = (b as u64).pow(3);
        let distinct_ordered_tuples = (b as u64) * (b as u64 - 1) * (b as u64 - 2);
        SmoothSetSummary {
            m,
            fb_size: b,
            ordered_tuples,
            distinct_ordered_tuples,
            smooth_map,
            smooth_dist_map,
            ops,
        }
    } else {
        for i in 0..b {
            for j in i..b {
                let s2 = curve.add(fb[i], fb[j], &mut ops);
                for (k, &pk) in fb.iter().enumerate().skip(j) {
                    let s3 = curve.add(s2, pk, &mut ops);
                    for (l, &pl) in fb.iter().enumerate().skip(k) {
                        let s4 = curve.add(s3, pl, &mut ops);
                        let weight: u64 = multiset4_weight(i, j, k, l);
                        *smooth_map.entry(s4).or_insert(0) += weight;
                        if i < j && j < k && k < l {
                            *smooth_dist_map.entry(s4).or_insert(0) += 24;
                        }
                    }
                }
            }
        }
        let ordered_tuples = (b as u64).pow(4);
        let distinct_ordered_tuples =
            (b as u64) * (b as u64 - 1) * (b as u64 - 2) * (b as u64 - 3);
        SmoothSetSummary {
            m,
            fb_size: b,
            ordered_tuples,
            distinct_ordered_tuples,
            smooth_map,
            smooth_dist_map,
            ops,
        }
    }
}

#[inline]
fn multiset4_weight(i: usize, j: usize, k: usize, l: usize) -> u64 {
    // Assumes i <= j <= k <= l
    let e1 = i == j;
    let e2 = j == k;
    let e3 = k == l;
    match (e1, e2, e3) {
        (true, true, true) => 1,    // aaaa: 4!/4! = 1
        (true, true, false) => 4,   // aaab: 4!/3! = 4
        (false, true, true) => 4,   // abbb: 4!/3! = 4
        (true, false, true) => 6,   // aabb: 4!/(2!2!) = 6
        (true, false, false) => 12, // aabc: 4!/2! = 12
        (false, true, false) => 12, // abbc: 4!/2! = 12
        (false, false, true) => 12, // abcc: 4!/2! = 12
        (false, false, false) => 24, // abcd: 4! = 24
    }
}

/// Naive nested-loop enumerator over V^m for brute-force cross-checking on small curves.
pub fn enumerate_smooth_set_naive(curve: &Curve, fb: &[Point], m: usize) -> (HashMap<Point, u64>, HashMap<Point, u64>) {
    assert!(m == 3 || m == 4);
    let b = fb.len();
    let mut ops = OpCounters::default();
    let mut smooth_map: HashMap<Point, u64> = HashMap::new();
    let mut smooth_dist_map: HashMap<Point, u64> = HashMap::new();
    if m == 3 {
        for i in 0..b {
            for j in 0..b {
                let s2 = curve.add(fb[i], fb[j], &mut ops);
                for (k, &pk) in fb.iter().enumerate() {
                    let s3 = curve.add(s2, pk, &mut ops);
                    *smooth_map.entry(s3).or_insert(0) += 1;
                    if i != j && j != k && i != k {
                        *smooth_dist_map.entry(s3).or_insert(0) += 1;
                    }
                }
            }
        }
    } else {
        for i in 0..b {
            for j in 0..b {
                let s2 = curve.add(fb[i], fb[j], &mut ops);
                for (k, &pk) in fb.iter().enumerate() {
                    let s3 = curve.add(s2, pk, &mut ops);
                    for (l, &pl) in fb.iter().enumerate() {
                        let s4 = curve.add(s3, pl, &mut ops);
                        *smooth_map.entry(s4).or_insert(0) += 1;
                        if i != j && i != k && i != l && j != k && j != l && k != l {
                            *smooth_dist_map.entry(s4).or_insert(0) += 1;
                        }
                    }
                }
            }
        }
    }
    (smooth_map, smooth_dist_map)
}

/// SplitMix64 mixing function for deterministic, uniform keyed hash labels.
#[inline]
pub fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

#[derive(Debug, Clone, Copy)]
pub struct HashCollisionMetrics {
    pub set_size: usize,
    pub l: usize,
    pub image_size: usize,
    pub max_fiber: usize,
    pub pairwise_rate: f64,
    pub excess_frac: f64,
    pub colliding_elem_frac: f64,
    pub pigeonhole_ok: bool,
}

/// Measure exact collision statistics for h(idx) = splitmix64(idx ^ key) % l on a set of point indices.
pub fn eval_hash_on_indices(indices: &[u64], l: usize, key: u64) -> HashCollisionMetrics {
    let n = indices.len();
    assert!(l > 0);
    let mut counts = vec![0u32; l];
    for &idx in indices {
        let bucket = (splitmix64(idx ^ key) % (l as u64)) as usize;
        counts[bucket] += 1;
    }
    let mut image_size = 0usize;
    let mut max_fiber = 0usize;
    let mut colliding_pairs = 0u64;
    let mut colliding_elems = 0usize;
    for &c in &counts {
        if c > 0 {
            image_size += 1;
            let cu = c as usize;
            if cu > max_fiber {
                max_fiber = cu;
            }
            if cu >= 2 {
                colliding_elems += cu;
                let c64 = c as u64;
                colliding_pairs += c64 * (c64 - 1) / 2;
            }
        }
    }
    let total_pairs = if n >= 2 {
        (n as u64) * ((n as u64) - 1) / 2
    } else {
        1
    };
    let pairwise_rate = (colliding_pairs as f64) / (total_pairs as f64);
    let excess_frac = if n > 0 {
        ((n - image_size) as f64) / (n as f64)
    } else {
        0.0
    };
    let colliding_elem_frac = if n > 0 {
        (colliding_elems as f64) / (n as f64)
    } else {
        0.0
    };
    let pigeonhole_ok = (n as u128) <= (max_fiber as u128) * (l as u128);
    HashCollisionMetrics {
        set_size: n,
        l,
        image_size,
        max_fiber,
        pairwise_rate,
        excess_frac,
        colliding_elem_frac,
        pigeonhole_ok,
    }
}

/// Deterministically sample a uniform random subset of [0, r) of exact size `k` (partial Fisher-Yates).
pub fn sample_random_subset_indices(r: usize, k: usize, seed: u64) -> Vec<u64> {
    assert!(k <= r);
    let mut pool: Vec<u64> = (0..r as u64).collect();
    let mut state = seed;
    for i in 0..k {
        state = splitmix64(state);
        let j = i + (state as usize) % (r - i);
        pool.swap(i, j);
    }
    pool.truncate(k);
    pool
}

/// Check negation closure and x-coordinate compression on S_m \ {O}.
#[derive(Debug, Clone, Copy)]
pub struct SymmetryCheck {
    pub non_inf_count: usize,
    pub distinct_x_count: usize,
    pub negation_closed: bool,
    pub x_compression_ratio: f64,
}

pub fn check_negation_symmetry(curve: &Curve, smooth_map: &HashMap<Point, u64>) -> SymmetryCheck {
    let mut non_inf_count = 0usize;
    let mut x_set: HashSet<u64> = HashSet::new();
    let mut negation_closed = true;
    for &pt in smooth_map.keys() {
        if let Point::Affine(x, _) = pt {
            non_inf_count += 1;
            x_set.insert(x);
            let neg_pt = curve.neg(pt);
            if !smooth_map.contains_key(&neg_pt) {
                negation_closed = false;
            }
        }
    }
    let distinct_x_count = x_set.len();
    let x_compression_ratio = if distinct_x_count > 0 {
        (non_inf_count as f64) / (distinct_x_count as f64)
    } else {
        0.0
    };
    SymmetryCheck {
        non_inf_count,
        distinct_x_count,
        negation_closed,
        x_compression_ratio,
    }
}

/// Factorial for small m.
pub fn factorial(m: usize) -> u64 {
    (1..=m as u64).product()
}

/// Map each point of E(F_p) to a unique canonical index in [0, r).
pub fn build_point_index(curve: &Curve) -> (Vec<Point>, HashMap<Point, u64>) {
    let pts = curve.all_points();
    let mut idx = HashMap::with_capacity(pts.len());
    for (i, &pt) in pts.iter().enumerate() {
        idx.insert(pt, i as u64);
    }
    (pts, idx)
}

/// Aggregate collision statistics across 10 seeds for a single L.
#[derive(Debug, Clone)]
pub struct LLevelSummary {
    pub divisor: usize,
    pub l: usize,
    pub sm_pairwise_mean: f64,
    pub comp_pairwise_mean: f64,
    pub rand_pairwise_mean: f64,
    pub sm_excess_mean: f64,
    pub comp_excess_mean: f64,
    pub rand_excess_mean: f64,
    pub sm_elem_mean: f64,
    pub comp_elem_mean: f64,
    pub rand_elem_mean: f64,
    pub sm_max_fiber_min: usize,
    pub sm_max_fiber_mean: f64,
    pub pigeonhole_violations: usize,
}

#[derive(Debug, Clone)]
pub struct CellResult {
    pub p: u64,
    pub curve_idx: usize,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub m: usize,
    pub m_fact: u64,
    pub fb_kind: FactorBaseKind,
    pub fb_size: usize,
    pub ordered_tuples: u64,
    pub distinct_ordered_tuples: u64,
    pub sm_size: usize,
    pub sm_dist_size: usize,
    pub sum_conservation_ok: bool,
    pub dist_conservation_ok: bool,
    pub mu_eff: f64,
    pub mu_dist: f64,
    pub c_inj: f64,
    pub r_inj_norm: f64,
    pub symmetry: SymmetryCheck,
    pub l_max_pair_1pct: Option<usize>,
    pub l_min_pair_1pct: Option<usize>,
    pub budget_ratio_inj: f64,
    pub budget_ratio_x: f64,
    pub ops: OpCounters,
    pub l_levels: Vec<LLevelSummary>,
}

pub fn run_cell(
    curve: &Curve,
    curve_idx: usize,
    m: usize,
    fb_kind: FactorBaseKind,
    l_divisors: &[usize],
    hash_seeds: &[u64],
    point_index: &HashMap<Point, u64>,
) -> CellResult {
    let b = factor_base_size(curve.order, m, fb_kind);
    let fb = build_factor_base(curve, b, fb_kind);
    let smooth = enumerate_smooth_set(curve, &fb, m);

    let sum_mult: u64 = smooth.smooth_map.values().sum();
    let sum_dist: u64 = smooth.smooth_dist_map.values().sum();
    let sum_conservation_ok = sum_mult == smooth.ordered_tuples;
    let dist_conservation_ok = sum_dist == smooth.distinct_ordered_tuples;

    let sm_size = smooth.smooth_map.len();
    let sm_dist_size = smooth.smooth_dist_map.len();
    let m_fact = factorial(m);
    let mu_eff = (smooth.ordered_tuples as f64) / (sm_size as f64);
    let mu_dist = (smooth.distinct_ordered_tuples as f64) / (sm_dist_size as f64);
    let c_inj = (curve.order as f64) / (sm_size as f64);
    let r_inj_norm = (sm_size as f64) / ((curve.order as f64) / (m_fact as f64));
    let symmetry = check_negation_symmetry(curve, &smooth.smooth_map);
    let budget_ratio_inj = c_inj / (m_fact as f64);
    let budget_ratio_x = if symmetry.distinct_x_count > 0 {
        ((curve.order as f64) / (symmetry.distinct_x_count as f64)) / (m_fact as f64)
    } else {
        0.0
    };

    // Build index sets for S_m and E \ S_m
    let mut sm_indices = Vec::with_capacity(sm_size);
    let mut is_smooth = vec![false; curve.order as usize];
    for pt in smooth.smooth_map.keys() {
        let idx = *point_index.get(pt).expect("point must be in E(F_p)");
        sm_indices.push(idx);
        is_smooth[idx as usize] = true;
    }
    let mut comp_indices = Vec::with_capacity((curve.order as usize) - sm_size);
    for (i, &flag) in is_smooth.iter().enumerate() {
        if !flag {
            comp_indices.push(i as u64);
        }
    }

    let mut l_levels = Vec::with_capacity(l_divisors.len());
    let mut l_max_pair_1pct: Option<usize> = None;
    let mut l_min_pair_1pct: Option<usize> = None;

    for &div in l_divisors {
        let l = (curve.order as usize) / div;
        let mut sm_pair_sum = 0.0;
        let mut comp_pair_sum = 0.0;
        let mut rand_pair_sum = 0.0;
        let mut sm_exc_sum = 0.0;
        let mut comp_exc_sum = 0.0;
        let mut rand_exc_sum = 0.0;
        let mut sm_elem_sum = 0.0;
        let mut comp_elem_sum = 0.0;
        let mut rand_elem_sum = 0.0;
        let mut sm_max_fiber_min = usize::MAX;
        let mut sm_max_fiber_sum = 0usize;
        let mut pigeonhole_violations = 0usize;

        for (s_idx, &seed) in hash_seeds.iter().enumerate() {
            let key = splitmix64(
                seed ^ ((curve.p << 20) ^ ((curve_idx as u64) << 16) ^ ((m as u64) << 12) ^ ((div as u64) << 4) ^ (s_idx as u64)),
            );
            let sm_m = eval_hash_on_indices(&sm_indices, l, key);
            let comp_m = eval_hash_on_indices(&comp_indices, l, key);
            let rand_indices = sample_random_subset_indices(curve.order as usize, sm_size, splitmix64(key ^ 0x55aa_55aa_55aa_55aa));
            let rand_m = eval_hash_on_indices(&rand_indices, l, key);

            sm_pair_sum += sm_m.pairwise_rate;
            comp_pair_sum += comp_m.pairwise_rate;
            rand_pair_sum += rand_m.pairwise_rate;
            sm_exc_sum += sm_m.excess_frac;
            comp_exc_sum += comp_m.excess_frac;
            rand_exc_sum += rand_m.excess_frac;
            sm_elem_sum += sm_m.colliding_elem_frac;
            comp_elem_sum += comp_m.colliding_elem_frac;
            rand_elem_sum += rand_m.colliding_elem_frac;
            if sm_m.max_fiber < sm_max_fiber_min {
                sm_max_fiber_min = sm_m.max_fiber;
            }
            sm_max_fiber_sum += sm_m.max_fiber;
            if !sm_m.pigeonhole_ok || !comp_m.pigeonhole_ok || !rand_m.pigeonhole_ok {
                pigeonhole_violations += 1;
            }
        }
        let n_seeds = hash_seeds.len() as f64;
        let sm_pairwise_mean = sm_pair_sum / n_seeds;
        if sm_pairwise_mean <= 0.01 {
            l_max_pair_1pct = Some(l_max_pair_1pct.map_or(l, |cur| cur.max(l)));
            l_min_pair_1pct = Some(l_min_pair_1pct.map_or(l, |cur| cur.min(l)));
        }
        l_levels.push(LLevelSummary {
            divisor: div,
            l,
            sm_pairwise_mean,
            comp_pairwise_mean: comp_pair_sum / n_seeds,
            rand_pairwise_mean: rand_pair_sum / n_seeds,
            sm_excess_mean: sm_exc_sum / n_seeds,
            comp_excess_mean: comp_exc_sum / n_seeds,
            rand_excess_mean: rand_exc_sum / n_seeds,
            sm_elem_mean: sm_elem_sum / n_seeds,
            comp_elem_mean: comp_elem_sum / n_seeds,
            rand_elem_mean: rand_elem_sum / n_seeds,
            sm_max_fiber_min,
            sm_max_fiber_mean: (sm_max_fiber_sum as f64) / n_seeds,
            pigeonhole_violations,
        });
    }

    CellResult {
        p: curve.p,
        curve_idx,
        a: curve.a,
        b: curve.b,
        r: curve.order,
        m,
        m_fact,
        fb_kind,
        fb_size: b,
        ordered_tuples: smooth.ordered_tuples,
        distinct_ordered_tuples: smooth.distinct_ordered_tuples,
        sm_size,
        sm_dist_size,
        sum_conservation_ok,
        dist_conservation_ok,
        mu_eff,
        mu_dist,
        c_inj,
        r_inj_norm,
        symmetry,
        l_max_pair_1pct,
        l_min_pair_1pct,
        budget_ratio_inj,
        budget_ratio_x,
        ops: smooth.ops,
        l_levels,
    }
}

/// Brute-force cross-check on p = 1009 for m in {3, 4} and both factor-base kinds.
pub fn run_bruteforce_crosscheck() -> BTreeMap<String, usize> {
    let curves = find_ordinary_prime_curves(1009, 1);
    let curve = curves[0];
    let mut mismatches = BTreeMap::new();
    for m in [3usize, 4] {
        for kind in [FactorBaseKind::Asym, FactorBaseKind::Sym] {
            let b = factor_base_size(curve.order, m, kind);
            let fb = build_factor_base(&curve, b, kind);
            let fast = enumerate_smooth_set(&curve, &fb, m);
            let (naive_all, naive_dist) = enumerate_smooth_set_naive(&curve, &fb, m);
            let mut mm = 0usize;
            if fast.smooth_map.len() != naive_all.len() {
                mm += 1;
            }
            for (k, v) in &naive_all {
                if fast.smooth_map.get(k) != Some(v) {
                    mm += 1;
                }
            }
            if fast.smooth_dist_map.len() != naive_dist.len() {
                mm += 1;
            }
            for (k, v) in &naive_dist {
                if fast.smooth_dist_map.get(k) != Some(v) {
                    mm += 1;
                }
            }
            mismatches.insert(format!("p1009_m{}_{}", m, kind.as_str()), mm);
        }
    }
    mismatches
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_curve_group_law_and_order() {
        let curves = find_ordinary_prime_curves(1009, 2);
        assert_eq!(curves.len(), 2);
        for c in &curves {
            assert!(is_prime(c.order));
            assert_ne!(c.order, c.p);
            let pts = c.all_points();
            assert_eq!(pts.len() as u64, c.order);
            let mut ops = OpCounters::default();
            for &pt in pts.iter().take(25) {
                assert!(c.is_on_curve(pt));
                let neg = c.neg(pt);
                assert!(c.is_on_curve(neg));
                assert_eq!(c.add(pt, neg, &mut ops), Point::Inf);
            }
        }
    }

    #[test]
    fn test_bruteforce_crosscheck_zero_mismatches() {
        let mm = run_bruteforce_crosscheck();
        assert_eq!(mm.len(), 4);
        for (k, v) in mm {
            assert_eq!(v, 0, "mismatch on {}", k);
        }
    }

    #[test]
    fn test_negation_symmetry_exact_2x() {
        let curves = find_ordinary_prime_curves(1009, 1);
        let curve = curves[0];
        let b = factor_base_size(curve.order, 3, FactorBaseKind::Sym);
        let fb = build_factor_base(&curve, b, FactorBaseKind::Sym);
        let smooth = enumerate_smooth_set(&curve, &fb, 3);
        let sym = check_negation_symmetry(&curve, &smooth.smooth_map);
        assert!(sym.negation_closed);
        assert!((sym.x_compression_ratio - 2.0).abs() < 1e-12);
    }

    #[test]
    fn test_pigeonhole_invariant() {
        let idxs: Vec<u64> = (0..500).collect();
        for l in [1usize, 7, 50, 500, 1000] {
            let m = eval_hash_on_indices(&idxs, l, 42);
            assert!(m.pigeonhole_ok);
        }
    }
}
