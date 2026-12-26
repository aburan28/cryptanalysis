#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG
// ============================================================================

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

    pub fn range_u64(&mut self, lo: u64, hi_inclusive: u64) -> u64 {
        assert!(lo <= hi_inclusive);
        let span = hi_inclusive - lo + 1;
        if span == 0 {
            return self.next_u64();
        }
        lo + (self.next_u64() % span)
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = (self.next_u64() as usize) % (i + 1);
            slice.swap(i, j);
        }
    }
}

// ============================================================================
// 2. Exact Field Operations & Accounting
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldOps {
    pub fmul: u64,
    pub finv: u64,
}

impl FieldOps {
    #[inline]
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }

    #[inline]
    pub fn add_assign(&mut self, other: FieldOps) {
        self.fmul += other.fmul;
        self.finv += other.finv;
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

#[inline]
pub fn mod_mul_c(a: u64, b: u64, p: u64, ops: &mut FieldOps) -> u64 {
    ops.fmul += 1;
    mod_mul(a, b, p)
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    if a == 0 || p <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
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
        t += p as i128;
    }
    Some(t as u64)
}

#[inline]
pub fn mod_inv_c(a: u64, p: u64, ops: &mut FieldOps) -> Option<u64> {
    ops.finv += 1;
    mod_inv(a, p)
}

/// Montgomery batch inversion: inverts all non-zero elements in `vals` using 1 inversion + 3(k-1) muls.
pub fn batch_inv(vals: &[u64], p: u64, ops: &mut FieldOps) -> Vec<u64> {
    let n = vals.len();
    if n == 0 {
        return Vec::new();
    }
    let mut prefix = vec![1u64; n];
    let mut acc = 1u64;
    for (i, &v) in vals.iter().enumerate() {
        prefix[i] = acc;
        if v != 0 {
            acc = mod_mul_c(acc, v, p, ops);
        }
    }
    let mut inv_acc = mod_inv_c(acc, p, ops).expect("non-zero batch product");
    let mut out = vec![0u64; n];
    for i in (0..n).rev() {
        let v = vals[i];
        if v != 0 {
            out[i] = mod_mul_c(inv_acc, prefix[i], p, ops);
            inv_acc = mod_mul_c(inv_acc, v, p, ops);
        }
    }
    out
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &small in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n.is_multiple_of(small) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a % n == 0 {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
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

pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) >> 2, p));
    }
    // Tonelli-Shanks
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, (q + 1) >> 1, p);
    while t != 1 {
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
    Some(r)
}

pub fn distinct_prime_factors(mut n: u64) -> Vec<u64> {
    let mut factors = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            factors.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        factors.push(n);
    }
    factors
}

pub fn find_primitive_root(p: u64) -> u64 {
    let phi = p - 1;
    let factors = distinct_prime_factors(phi);
    for g in 2..p {
        let mut ok = true;
        for &q in &factors {
            if mod_pow(g, phi / q, p) == 1 {
                ok = false;
                break;
            }
        }
        if ok {
            return g;
        }
    }
    unreachable!("prime p always has a primitive root");
}

// ============================================================================
// 3. Elliptic Curve E(F_p): y^2 = x^3 + a x + b
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

impl Point {
    #[inline]
    pub fn pack(self) -> u64 {
        match self {
            Point::Inf => u64::MAX,
            Point::Aff(x, y) => (x << 24) | y,
        }
    }

    #[inline]
    pub fn unpack(k: u64) -> Self {
        if k == u64::MAX {
            Point::Inf
        } else {
            Point::Aff(k >> 24, k & ((1u64 << 24) - 1))
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
    pub bits: u32,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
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
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    Point::Aff(x, 0)
                } else {
                    Point::Aff(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point, ops: &mut FieldOps) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling
                    let x1_sq = mod_mul_c(x1, x1, self.p, ops);
                    let num = mod_add(
                        mod_add(mod_add(x1_sq, x1_sq, self.p), x1_sq, self.p),
                        self.a,
                        self.p,
                    );
                    let den = mod_add(y1, y1, self.p);
                    let inv = mod_inv_c(den, self.p, ops).expect("non-zero 2y");
                    let lam = mod_mul_c(num, inv, self.p, ops);
                    let lam2 = mod_mul_c(lam, lam, self.p, ops);
                    let x3 = mod_sub(mod_sub(lam2, x1, self.p), x1, self.p);
                    let y3 = mod_sub(
                        mod_mul_c(lam, mod_sub(x1, x3, self.p), self.p, ops),
                        y1,
                        self.p,
                    );
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv = mod_inv_c(den, self.p, ops).expect("non-zero dx");
                    let lam = mod_mul_c(num, inv, self.p, ops);
                    let lam2 = mod_mul_c(lam, lam, self.p, ops);
                    let x3 = mod_sub(mod_sub(lam2, x1, self.p), x2, self.p);
                    let y3 = mod_sub(
                        mod_mul_c(lam, mod_sub(x1, x3, self.p), self.p, ops),
                        y1,
                        self.p,
                    );
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn sub(&self, p1: Point, p2: Point, ops: &mut FieldOps) -> Point {
        self.add(p1, self.neg(p2), ops)
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point, ops: &mut FieldOps) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ops);
            }
        }
        acc
    }

    pub fn point_for_x_canonical(&self, x: u64) -> Option<Point> {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
        let y = sqrt_mod_p(rhs, self.p)?;
        let yc = y.min(self.p - y);
        Some(Point::Aff(x, yc))
    }
}

/// Exact Legendre point counting (used in unit tests to cross-check Shanks-Mestre BSGS).
pub fn count_points_legendre(p: u64, a: u64, b: u64) -> u64 {
    let mut sum: i64 = (p as i64) + 1;
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
        sum += legendre_symbol(rhs, p) as i64;
    }
    sum as u64
}

/// Fast Shanks-Mestre BSGS order check for prime-order curves over p >= 37.
/// Returns `Some((N, G))` if E(F_p) has prime order N != p and G != Inf is a generator.
pub fn find_prime_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    let tmp_curve = Curve {
        p,
        a,
        b,
        n: 0,
        g: Point::Inf,
        bits: 0,
    };
    let mut ops = FieldOps::default();
    // Pick a random point G != Inf
    let mut g = Point::Inf;
    for _ in 0..64 {
        let x = rng.range_u64(1, p - 1);
        if let Some(pt) = tmp_curve.point_for_x_canonical(x) {
            if let Point::Aff(_, y) = pt {
                if y != 0 {
                    g = pt;
                    break;
                }
            }
        }
    }
    if g == Point::Inf {
        return None;
    }

    let bound = (2.0 * (p as f64).sqrt()).floor() as u64;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(2);

    // Baby steps: [j]G for j in 0..m
    let mut baby: HashMap<u64, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.insert(cur.pack(), j);
        cur = tmp_curve.add(cur, g, &mut ops);
    }

    // Giant steps: [lo + i*m]G == Inf => [lo + i*m]G matches Inf, or
    // [lo + i*m + j]G == Inf <=> [lo + i*m]G == [-j]G
    let step = tmp_curve.scalar_mul(m, g, &mut ops);
    let mut giant = tmp_curve.scalar_mul(lo, g, &mut ops);
    let max_i = (width / m) + 2;
    let mut candidates = Vec::new();
    for i in 0..=max_i {
        let neg_giant = tmp_curve.neg(giant);
        if let Some(&j) = baby.get(&neg_giant.pack()) {
            let n_cand = lo + i * m + j;
            if n_cand >= lo && n_cand <= hi {
                candidates.push(n_cand);
            }
        }
        giant = tmp_curve.add(giant, step, &mut ops);
    }
    if candidates.len() != 1 {
        return None;
    }
    let n = candidates[0];
    if n == p || !is_prime_u64(n) {
        return None;
    }
    // Verify [n]G == Inf (and since p >= 37, 2*lo > hi so unique prime multiple in Hasse interval)
    if tmp_curve.scalar_mul(n, g, &mut ops) != Point::Inf {
        return None;
    }
    Some((n, g))
}

pub fn generate_prime_order_curve(
    bits: u32,
    min_p: u64,
    rng: &mut SplitMix64,
    used_primes: &mut HashSet<u64>,
) -> Curve {
    let lo = (1u64 << (bits - 1)).max(min_p);
    let hi = (1u64 << bits) - 1;
    loop {
        let p_cand = rng.range_u64(lo, hi) | 1;
        if p_cand > hi || !is_prime_u64(p_cand) || used_primes.contains(&p_cand) {
            continue;
        }
        for _ in 0..48 {
            let a = rng.range_u64(1, p_cand - 1);
            let b = rng.range_u64(1, p_cand - 1);
            // Discriminant: 4a^3 + 27b^2 != 0 mod p (and a!=0, b!=0 => j != 0, 1728)
            let a3 = mod_mul(mod_mul(a, a, p_cand), a, p_cand);
            let b2 = mod_mul(b, b, p_cand);
            let disc = mod_add(mod_mul(4, a3, p_cand), mod_mul(27, b2, p_cand), p_cand);
            if disc == 0 {
                continue;
            }
            if let Some((n, g)) = find_prime_order_bsgs(p_cand, a, b, rng) {
                if n > 256 {
                    used_primes.insert(p_cand);
                    return Curve {
                        p: p_cand,
                        a,
                        b,
                        n,
                        g,
                        bits,
                    };
                }
            }
        }
    }
}

// ============================================================================
// 4. Exact Additive / Multiplicative / Elliptic-Curve Energy & Doubling
// ============================================================================

#[derive(Clone, Debug)]
pub struct GroupEnergyStats {
    pub size: usize,
    pub sumset_size: usize,
    pub diffset_size: usize,
    pub doubling: f64,
    pub energy_sum: u64,
    pub energy_diff: u64,
    pub max_nonzero_diff_mult: u64,
    pub best_diff_key: u64,
    pub cs_product: f64,
}

pub fn expected_random_energy(m: usize, group_order: u64) -> f64 {
    let mf = m as f64;
    let nf = group_order as f64;
    2.0 * mf * mf - mf + (mf * mf * (mf - 1.0) * (mf - 1.0)) / nf
}

pub fn expected_birthday_sumset(m: usize, group_order: u64) -> f64 {
    let mf = m as f64;
    let nf = group_order as f64;
    let pairs = mf * (mf + 1.0) * 0.5;
    nf * (1.0 - (-pairs / nf).exp())
}

fn summarize_weighted_keys(keys: &mut [(u64, u64)]) -> (usize, u64, u64, u64) {
    keys.sort_unstable_by_key(|&(k, _)| k);
    let mut distinct = 0usize;
    let mut energy = 0u64;
    let mut max_nonzero_mult = 0u64;
    let mut best_nonzero_key = u64::MAX;
    let mut i = 0usize;
    while i < keys.len() {
        let k = keys[i].0;
        let mut mult = 0u64;
        while i < keys.len() && keys[i].0 == k {
            mult += keys[i].1;
            i += 1;
        }
        distinct += 1;
        energy += mult * mult;
        if k != u64::MAX && mult > max_nonzero_mult {
            max_nonzero_mult = mult;
            best_nonzero_key = k;
        }
    }
    (distinct, energy, max_nonzero_mult, best_nonzero_key)
}

/// Exact F_p^+ additive energy & sumset / difference-set stats for distinct elements in F_p.
pub fn fp_additive_stats(elems: &[u64], p: u64) -> GroupEnergyStats {
    let m = elems.len();
    let mut sum_keys = Vec::with_capacity(m * (m + 1) / 2);
    let mut diff_keys = Vec::with_capacity(m * m);
    for i in 0..m {
        let a = elems[i];
        sum_keys.push((mod_add(a, a, p), 1));
        diff_keys.push((u64::MAX, 1)); // zero difference tagged with u64::MAX
        for &b in &elems[(i + 1)..m] {
            sum_keys.push((mod_add(a, b, p), 2));
            let d1 = mod_sub(a, b, p);
            let d2 = mod_sub(b, a, p);
            diff_keys.push((if d1 == 0 { u64::MAX } else { d1 }, 1));
            diff_keys.push((if d2 == 0 { u64::MAX } else { d2 }, 1));
        }
    }
    let (sumset_size, energy_sum, _, _) = summarize_weighted_keys(&mut sum_keys);
    let (diffset_size, energy_diff, max_nonzero_diff_mult, best_diff_key) =
        summarize_weighted_keys(&mut diff_keys);
    assert_eq!(energy_sum, energy_diff, "E_+(A) == E_-(A) invariant");
    let m4 = (m as f64).powi(4);
    GroupEnergyStats {
        size: m,
        sumset_size,
        diffset_size,
        doubling: (sumset_size as f64) / (m as f64),
        energy_sum,
        energy_diff,
        max_nonzero_diff_mult,
        best_diff_key,
        cs_product: ((sumset_size as f64) * (energy_sum as f64)) / m4,
    }
}

/// Exact F_p^* multiplicative energy & product-set / ratio-set stats (excludes 0 if present).
pub fn fp_multiplicative_stats(elems: &[u64], p: u64) -> GroupEnergyStats {
    let nz: Vec<u64> = elems.iter().copied().filter(|&x| x != 0).collect();
    let m = nz.len();
    let invs: Vec<u64> = nz.iter().map(|&x| mod_inv(x, p).unwrap()).collect();
    let mut prod_keys = Vec::with_capacity(m * (m + 1) / 2);
    let mut quot_keys = Vec::with_capacity(m * m);
    for i in 0..m {
        let a = nz[i];
        prod_keys.push((mod_mul(a, a, p), 1));
        quot_keys.push((u64::MAX, 1)); // identity ratio 1 tagged with u64::MAX
        for j in (i + 1)..m {
            let b = nz[j];
            prod_keys.push((mod_mul(a, b, p), 2));
            let q1 = mod_mul(a, invs[j], p);
            let q2 = mod_mul(b, invs[i], p);
            quot_keys.push((if q1 == 1 { u64::MAX } else { q1 }, 1));
            quot_keys.push((if q2 == 1 { u64::MAX } else { q2 }, 1));
        }
    }
    let (sumset_size, energy_sum, _, _) = summarize_weighted_keys(&mut prod_keys);
    let (diffset_size, energy_diff, max_nonzero_diff_mult, best_diff_key) =
        summarize_weighted_keys(&mut quot_keys);
    assert_eq!(energy_sum, energy_diff, "E_*(A) == E_/(A) invariant");
    let m4 = (m as f64).powi(4);
    GroupEnergyStats {
        size: m,
        sumset_size,
        diffset_size,
        doubling: (sumset_size as f64) / (m as f64),
        energy_sum,
        energy_diff,
        max_nonzero_diff_mult,
        best_diff_key,
        cs_product: ((sumset_size as f64) * (energy_sum as f64)) / m4,
    }
}

/// Shared-denominator Montgomery batch calculation of BOTH B +_E B and B -_E B on E(F_p).
/// Returns exact GroupEnergyStats and full non-zero difference histogram if requested.
pub fn ec_energy_stats(
    curve: &Curve,
    pts: &[Point],
    ops: &mut FieldOps,
    collect_diff_hist: bool,
) -> (GroupEnergyStats, Vec<(u64, u64)>) {
    let m = pts.len();
    let p = curve.p;
    let mut sum_keys: Vec<(u64, u64)> = Vec::with_capacity(m * (m + 1) / 2);
    let mut diff_keys: Vec<(u64, u64)> = Vec::with_capacity(m * m);

    // Precompute doublings 2*P_i
    let mut doubles = Vec::with_capacity(m);
    for &pt in pts {
        doubles.push(curve.add(pt, pt, ops));
    }

    let mut dxs: Vec<u64> = Vec::with_capacity(m);
    let mut pair_js: Vec<usize> = Vec::with_capacity(m);

    for i in 0..m {
        // Diagonal (i, i)
        sum_keys.push((doubles[i].pack(), 1));
        diff_keys.push((Point::Inf.pack(), 1));

        let Point::Aff(xi, yi) = pts[i] else {
            panic!("factor base must contain affine points");
        };

        dxs.clear();
        pair_js.clear();
        for j in (i + 1)..m {
            let Point::Aff(xj, yj) = pts[j] else {
                panic!("factor base must contain affine points");
            };
            if xi == xj {
                // Opposite points: P_i + P_j = Inf, P_i - P_j = 2 P_i, P_j - P_i = 2 P_j
                sum_keys.push((Point::Inf.pack(), 2));
                if yj == yi {
                    // Identical points shouldn't happen in a set, handle gracefully
                    diff_keys.push((Point::Inf.pack(), 2));
                } else {
                    diff_keys.push((doubles[i].pack(), 1));
                    diff_keys.push((doubles[j].pack(), 1));
                }
            } else {
                dxs.push(mod_sub(xj, xi, p));
                pair_js.push(j);
            }
        }

        if !dxs.is_empty() {
            let inv_dxs = batch_inv(&dxs, p, ops);
            for (idx, &j) in pair_js.iter().enumerate() {
                let Point::Aff(xj, yj) = pts[j] else {
                    unreachable!();
                };
                let inv_dx = inv_dxs[idx];

                // P_i + P_j: lam = (yj - yi) * inv_dx
                let dy_add = mod_sub(yj, yi, p);
                let lam_add = mod_mul_c(dy_add, inv_dx, p, ops);
                let lam_add2 = mod_mul_c(lam_add, lam_add, p, ops);
                let x_add = mod_sub(mod_sub(lam_add2, xi, p), xj, p);
                let y_add = mod_sub(mod_mul_c(lam_add, mod_sub(xi, x_add, p), p, ops), yi, p);
                sum_keys.push((Point::Aff(x_add, y_add).pack(), 2));

                // P_i - P_j = P_i + (xj, -yj): lam = (-yj - yi) * inv_dx
                let neg_yj = if yj == 0 { 0 } else { p - yj };
                let dy_sub = mod_sub(neg_yj, yi, p);
                let lam_sub = mod_mul_c(dy_sub, inv_dx, p, ops);
                let lam_sub2 = mod_mul_c(lam_sub, lam_sub, p, ops);
                let x_sub = mod_sub(mod_sub(lam_sub2, xi, p), xj, p);
                let y_sub = mod_sub(mod_mul_c(lam_sub, mod_sub(xi, x_sub, p), p, ops), yi, p);
                let neg_y_sub = if y_sub == 0 { 0 } else { p - y_sub };
                diff_keys.push((Point::Aff(x_sub, y_sub).pack(), 1));
                diff_keys.push((Point::Aff(x_sub, neg_y_sub).pack(), 1));
            }
        }
    }

    let (sumset_size, energy_sum, _, _) = summarize_weighted_keys(&mut sum_keys);

    diff_keys.sort_unstable_by_key(|&(k, _)| k);
    let mut diffset_size = 0usize;
    let mut energy_diff = 0u64;
    let mut max_nonzero_diff_mult = 0u64;
    let mut best_diff_key = u64::MAX;
    let mut hist_out = Vec::new();

    let mut i = 0usize;
    while i < diff_keys.len() {
        let k = diff_keys[i].0;
        let mut mult = 0u64;
        while i < diff_keys.len() && diff_keys[i].0 == k {
            mult += diff_keys[i].1;
            i += 1;
        }
        diffset_size += 1;
        energy_diff += mult * mult;
        if k != Point::Inf.pack() {
            if mult > max_nonzero_diff_mult {
                max_nonzero_diff_mult = mult;
                best_diff_key = k;
            }
            if collect_diff_hist {
                hist_out.push((k, mult));
            }
        }
    }

    assert_eq!(
        energy_sum, energy_diff,
        "exact EC energy invariant E_E(B+B) == E_E(B-B)"
    );
    let m4 = (m as f64).powi(4);
    let stats = GroupEnergyStats {
        size: m,
        sumset_size,
        diffset_size,
        doubling: (sumset_size as f64) / (m as f64),
        energy_sum,
        energy_diff,
        max_nonzero_diff_mult,
        best_diff_key,
        cs_product: ((sumset_size as f64) * (energy_sum as f64)) / m4,
    };
    (stats, hist_out)
}

// ============================================================================
// 5. Coordinate-Defined Factor Bases (Panel 3 & Panel 4)
// ============================================================================

pub fn build_factor_base(curve: &Curve, kind: &str, target_m: usize) -> Vec<Point> {
    let p = curve.p;
    let mut out = Vec::with_capacity(target_m);
    match kind {
        "small_x" => {
            for x in 1..p {
                if let Some(pt) = curve.point_for_x_canonical(x) {
                    out.push(pt);
                    if out.len() == target_m {
                        break;
                    }
                }
            }
        }
        "smooth_13" => {
            // Generate all 13-smooth integers < p in ascending order
            let mut nums = vec![1u64];
            for &q in &[2u64, 3, 5, 7, 11, 13] {
                let mut next = Vec::new();
                for &v in &nums {
                    let mut cur = v;
                    while cur < p {
                        next.push(cur);
                        match cur.checked_mul(q) {
                            Some(nv) => cur = nv,
                            None => break,
                        }
                    }
                }
                nums = next;
            }
            nums.sort_unstable();
            nums.dedup();
            for x in nums {
                if let Some(pt) = curve.point_for_x_canonical(x) {
                    out.push(pt);
                    if out.len() == target_m {
                        break;
                    }
                }
            }
        }
        "qr_x" => {
            for x in 1..p {
                if legendre_symbol(x, p) == 1 {
                    if let Some(pt) = curve.point_for_x_canonical(x) {
                        out.push(pt);
                        if out.len() == target_m {
                            break;
                        }
                    }
                }
            }
        }
        "low_hw" => {
            let max_bits = 64 - p.leading_zeros();
            'outer: for hw in 1..=max_bits {
                for x in 1..p {
                    if x.count_ones() == hw {
                        if let Some(pt) = curve.point_for_x_canonical(x) {
                            out.push(pt);
                            if out.len() == target_m {
                                break 'outer;
                            }
                        }
                    }
                }
            }
        }
        _ => panic!("unknown factor base kind: {kind}"),
    }
    out
}

// ============================================================================
// 6. Live BSG Popular-Difference Extractor & Solver (Panels 2 & 4)
// ============================================================================

#[derive(Clone, Debug)]
pub struct BsgProbeResult {
    pub energy_sum: u64,
    pub energy_over_2m2: f64,
    pub energy_ratio: f64,
    pub doubling: f64,
    pub max_nonzero_diff_mult: u64,
    pub popular_diff_count: usize,
    pub core_len: usize,
    pub recovered_k: Option<u64>,
    pub verified: bool,
    pub extract_ops30: u64,
    pub online_ops30: u64,
    pub total_ops30: u64,
    pub wall_ms: f64,
    pub peak_bytes: usize,
}

/// Live Balog-Szemeredi-Gowers popular-difference core extractor and short-interval solver.
/// Given ONLY an unlabeled factor base `pts`, threshold `tau`, target `q`, and search width `w`:
/// 1. Computes exact B -_E B difference histogram via Montgomery batch inversion.
/// 2. Thresholds popular differences r_{B-B}(D) >= tau.
/// 3. Extracts the longest D*-chain in B (blindly recovering the dense BSG AP core).
/// 4. Uses P_start cancellation `Q + chain[0] - [t*L]D* == chain[j]` to solve k in [1, w].
pub fn run_bsg_popular_diff_solver(
    curve: &Curve,
    pts: &[Point],
    tau: u64,
    q: Point,
    w: u64,
) -> BsgProbeResult {
    let t0 = Instant::now();
    let mut extract_ops = FieldOps::default();
    let (stats, diff_hist) = ec_energy_stats(curve, pts, &mut extract_ops, true);
    let e_rand = expected_random_energy(pts.len(), curve.n);
    let energy_ratio = (stats.energy_sum as f64) / e_rand;
    let energy_over_2m2 =
        (stats.energy_sum as f64) / (2.0 * (pts.len() as f64) * (pts.len() as f64));

    let popular_diff_count = diff_hist.iter().filter(|&&(_, c)| c >= tau).count();
    let peak_bytes = pts.len() * 16 + diff_hist.len() * 16;

    if stats.max_nonzero_diff_mult < tau || stats.best_diff_key == Point::Inf.pack() {
        return BsgProbeResult {
            energy_sum: stats.energy_sum,
            energy_over_2m2,
            energy_ratio,
            doubling: stats.doubling,
            max_nonzero_diff_mult: stats.max_nonzero_diff_mult,
            popular_diff_count,
            core_len: 0,
            recovered_k: None,
            verified: false,
            extract_ops30: extract_ops.ops30(),
            online_ops30: 0,
            total_ops30: extract_ops.ops30(),
            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
            peak_bytes,
        };
    }

    // Build point set for O(1) membership during BSG chain extraction.
    // Check top popular differences (deduping D and -D) and pick the one yielding
    // the longest arithmetic chain in B (cleanly separates step G of length 64 from 2G of length 32).
    let pt_set: HashSet<u64> = pts.iter().map(|pt| pt.pack()).collect();
    let mut pop_cands: Vec<(u64, u64)> = diff_hist
        .iter()
        .copied()
        .filter(|&(_, c)| c >= tau)
        .collect();
    pop_cands.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

    let mut seen_steps: HashSet<u64> = HashSet::new();
    let mut best_step = Point::Inf;
    let mut best_chain: Vec<Point> = Vec::new();
    let mut checked = 0usize;

    for &(cand_key, _) in &pop_cands {
        if checked >= 8 {
            break;
        }
        let cand_step = Point::unpack(cand_key);
        let neg_cand = curve.neg(cand_step);
        if seen_steps.contains(&cand_key) || seen_steps.contains(&neg_cand.pack()) {
            continue;
        }
        seen_steps.insert(cand_key);
        checked += 1;

        let mut visited: HashSet<u64> = HashSet::new();
        for &p_pt in pts {
            let pk = p_pt.pack();
            if visited.contains(&pk) {
                continue;
            }
            let prev = curve.add(p_pt, neg_cand, &mut extract_ops);
            if pt_set.contains(&prev.pack()) {
                continue;
            }
            let mut chain = vec![p_pt];
            visited.insert(pk);
            let mut cur = p_pt;
            loop {
                let nxt = curve.add(cur, cand_step, &mut extract_ops);
                let nk = nxt.pack();
                if pt_set.contains(&nk) && !visited.contains(&nk) {
                    chain.push(nxt);
                    visited.insert(nk);
                    cur = nxt;
                } else {
                    break;
                }
            }
            if chain.len() > best_chain.len() {
                best_chain = chain;
                best_step = cand_step;
            }
        }
    }

    let mut step = best_step;
    let core_len = best_chain.len();
    let mut online_ops = FieldOps::default();

    // Orient step with G if D* == -G
    if step == curve.neg(curve.g) {
        step = curve.g;
        best_chain.reverse();
    }

    let mut recovered_k = None;
    let mut verified = false;
    if core_len > 0 && step == curve.g {
        let mut chain_map: HashMap<u64, u64> = HashMap::with_capacity(core_len);
        for (idx, &cp) in best_chain.iter().enumerate() {
            chain_map.insert(cp.pack(), idx as u64);
        }
        let stride = core_len as u64;
        // Strided giant-step using P_start cancellation:
        // Q + chain[0] - [t*stride]G == chain[j] => Q = [t*stride + j]G
        let neg_stride_g = curve.neg(curve.scalar_mul(stride, step, &mut online_ops));
        let mut cur = curve.add(q, best_chain[0], &mut online_ops);
        let max_t = (w / stride) + 1;
        for t in 0..=max_t {
            if let Some(&j) = chain_map.get(&cur.pack()) {
                let k_cand = t * stride + j;
                let mut vops = FieldOps::default();
                if curve.scalar_mul(k_cand, curve.g, &mut vops) == q {
                    recovered_k = Some(k_cand);
                    verified = true;
                    break;
                }
            }
            cur = curve.add(cur, neg_stride_g, &mut online_ops);
        }
    }

    let extract_ops30 = extract_ops.ops30();
    let online_ops30 = online_ops.ops30();
    BsgProbeResult {
        energy_sum: stats.energy_sum,
        energy_over_2m2,
        energy_ratio,
        doubling: stats.doubling,
        max_nonzero_diff_mult: stats.max_nonzero_diff_mult,
        popular_diff_count,
        core_len,
        recovered_k,
        verified,
        extract_ops30,
        online_ops30,
        total_ops30: extract_ops30 + online_ops30,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        peak_bytes,
    }
}

// ============================================================================
// 7. W=16 Negation-Map Pollard Rho with Brent Cycle Detection (Panel 4)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub ec_steps: u64,
    pub ops30: u64,
    pub wall_ms: f64,
    pub peak_bytes: usize,
    pub restarts: u64,
}

pub fn pollard_rho_w16_neg(curve: &Curve, q: Point, rng: &mut SplitMix64) -> RhoResult {
    let t0 = Instant::now();
    const W: usize = 16;
    let n = curve.n;
    let p = curve.p;
    let mut ops = FieldOps::default();
    let mut ec_steps = 0u64;
    let mut restarts = 0u64;

    // Precompute W=16 step table: 16 * 32 B + 96 B state = 608 B O(1) RAM
    let peak_bytes = W * 32 + 96;

    loop {
        // O(W) powers-of-two doubling step table: {c*2^i*G, c*2^i*Q} (i=0..7),
        // requiring only 14 EC doublings independent of log(N).
        let mut step_pts = [Point::Inf; W];
        let mut step_a = [0u64; W];
        let mut step_b = [0u64; W];
        let seed_mult = (2 * restarts + 1) % n;
        let base_g = if restarts == 0 {
            curve.g
        } else {
            curve.scalar_mul(seed_mult, curve.g, &mut ops)
        };
        let base_q = if restarts == 0 {
            q
        } else {
            curve.scalar_mul(seed_mult, q, &mut ops)
        };
        let mut cur_g = base_g;
        let mut cur_a = seed_mult;
        let mut cur_q = base_q;
        let mut cur_b = seed_mult;
        for i in 0..(W / 2) {
            step_pts[i] = cur_g;
            step_a[i] = cur_a;
            step_b[i] = 0;
            step_pts[W / 2 + i] = cur_q;
            step_a[W / 2 + i] = 0;
            step_b[W / 2 + i] = cur_b;
            if i + 1 < W / 2 {
                cur_g = curve.add(cur_g, cur_g, &mut ops);
                cur_a = mod_add(cur_a, cur_a, n);
                cur_q = curve.add(cur_q, cur_q, &mut ops);
                cur_b = mod_add(cur_b, cur_b, n);
            }
        }

        let canon = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
            match pt {
                Point::Inf => (Point::Inf, a, b),
                Point::Aff(x, y) => {
                    if y > p / 2 {
                        (
                            Point::Aff(x, p - y),
                            if a == 0 { 0 } else { n - a },
                            if b == 0 { 0 } else { n - b },
                        )
                    } else {
                        (pt, a, b)
                    }
                }
            }
        };

        let next_state = |pt: Point, a: u64, b: u64, ops: &mut FieldOps| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0,
                Point::Aff(x, _) => (x as usize) & (W - 1),
            };
            let npt = curve.add(pt, step_pts[idx], ops);
            let na = mod_add(a, step_a[idx], n);
            let nb = mod_add(b, step_b[idx], n);
            // Deterministic Wiener-Zuccherato fruitless 2-cycle escape:
            // If canonicalization negates npt AND the canonicalized x-coordinate hashes back
            // to the same step index `idx`, replace with a deterministic doubling step 2*pt.
            if let Point::Aff(nx, ny) = npt {
                if ny > p / 2 && ((nx as usize) & (W - 1)) == idx {
                    let dbl = curve.add(pt, pt, ops);
                    let da = mod_add(a, a, n);
                    let db = mod_add(b, b, n);
                    return canon(dbl, da, db);
                }
            }
            canon(npt, na, nb)
        };

        let i0 = (rng.next_u64() as usize) & (W - 1);
        let i1 = (rng.next_u64() as usize) & (W - 1);
        let a0 = mod_add(step_a[i0], step_a[i1], n);
        let b0 = mod_add(step_b[i0], step_b[i1], n);
        let p0 = curve.add(step_pts[i0], step_pts[i1], &mut ops);
        let (mut tort_p, mut tort_a, mut tort_b) = canon(p0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) = next_state(tort_p, tort_a, tort_b, &mut ops);
        ec_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps_this_try = ((n as f64).sqrt() * 24.0) as u64 + 256;
        let mut steps_try = 0u64;
        let mut found = false;

        while tort_p != hare_p && steps_try < max_steps_this_try {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let ns = next_state(hare_p, hare_a, hare_b, &mut ops);
            hare_p = ns.0;
            hare_a = ns.1;
            hare_b = ns.2;
            lam += 1;
            ec_steps += 1;
            steps_try += 1;
        }

        if tort_p == hare_p {
            // Check both + and - since canonicalization identifies P and -P
            let da = mod_sub(tort_a, hare_a, n);
            let db = mod_sub(hare_b, tort_b, n);
            if db != 0 {
                if let Some(inv_db) = mod_inv(db, n) {
                    let k = mod_mul(da, inv_db, n);
                    let mut vops = FieldOps::default();
                    if curve.scalar_mul(k, curve.g, &mut vops) == q {
                        return RhoResult {
                            recovered_k: k,
                            verified: true,
                            ec_steps,
                            ops30: ops.ops30(),
                            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            peak_bytes,
                            restarts,
                        };
                    }
                    let k_neg = if k == 0 { 0 } else { n - k };
                    if curve.scalar_mul(k_neg, curve.g, &mut vops) == q {
                        return RhoResult {
                            recovered_k: k_neg,
                            verified: true,
                            ec_steps,
                            ops30: ops.ops30(),
                            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            peak_bytes,
                            restarts,
                        };
                    }
                }
            }
            let da_sum = mod_add(tort_a, hare_a, n);
            let db_sum = mod_add(tort_b, hare_b, n);
            if db_sum != 0 {
                if let Some(inv_db) = mod_inv(db_sum, n) {
                    let k_neg = mod_mul(da_sum, inv_db, n);
                    let k = if k_neg == 0 { 0 } else { n - k_neg };
                    let mut vops = FieldOps::default();
                    if curve.scalar_mul(k, curve.g, &mut vops) == q {
                        return RhoResult {
                            recovered_k: k,
                            verified: true,
                            ec_steps,
                            ops30: ops.ops30(),
                            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            peak_bytes,
                            restarts,
                        };
                    }
                }
            }
            found = true;
        }
        let _ = found;
        restarts += 1;
    }
}

// ============================================================================
// 8. OLS Log2-Log2 Scaling Regression with 95% CI
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci_lo: f64,
    pub ci_hi: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0 | 1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11..=15 => 2.160,
        16..=20 => 2.093,
        21..=30 => 2.045,
        31..=60 => 2.000,
        _ => 1.960,
    }
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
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
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let pred = intercept + slope * xs[i];
        let err = ys[i] - pred;
        sse += err * err;
    }
    let r2 = if syy > 1e-18 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let df = n - 2;
    let se_slope = if sxx > 0.0 {
        ((sse / (df as f64)) / sxx).sqrt()
    } else {
        0.0
    };
    let half = t_crit_95(df) * se_slope;
    OlsFit {
        slope,
        intercept,
        r2,
        ci_lo: slope - half,
        ci_hi: slope + half,
        n,
    }
}

// ============================================================================
// 9. Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_shanks_mestre_matches_legendre() {
        let mut rng = SplitMix64::new(42);
        let mut used = HashSet::new();
        for bits in [10u32, 11, 12, 13] {
            let c = generate_prime_order_curve(bits, 600, &mut rng, &mut used);
            let exact = count_points_legendre(c.p, c.a, c.b);
            assert_eq!(c.n, exact, "Shanks-Mestre must match exact Legendre count");
            assert!(is_prime_u64(c.n));
            assert_ne!(c.n, c.p);
            assert!(c.is_on_curve(c.g));
        }
    }

    #[test]
    fn test_exact_ap_gp_ec_ap_formulas() {
        let mut rng = SplitMix64::new(99);
        let mut used = HashSet::new();
        let c = generate_prime_order_curve(12, 2000, &mut rng, &mut used);
        let g_prim = find_primitive_root(c.p);
        for &m in &[16usize, 32, 64] {
            let expected_energy = (2 * (m as u64).pow(3) + (m as u64)) / 3;
            let expected_sumset = 2 * m - 1;

            let ap: Vec<u64> = (1..=(m as u64)).collect();
            let s_ap = fp_additive_stats(&ap, c.p);
            assert_eq!(s_ap.sumset_size, expected_sumset);
            assert_eq!(s_ap.energy_sum, expected_energy);
            assert!(s_ap.cs_product >= 1.0 - 1e-12);

            let mut gp = Vec::with_capacity(m);
            let mut cur = g_prim;
            for _ in 0..m {
                gp.push(cur);
                cur = mod_mul(cur, g_prim, c.p);
            }
            let s_gp = fp_multiplicative_stats(&gp, c.p);
            assert_eq!(s_gp.sumset_size, expected_sumset);
            assert_eq!(s_gp.energy_sum, expected_energy);

            let mut ops = FieldOps::default();
            let mut ec_ap = Vec::with_capacity(m);
            let mut pt = c.g;
            for _ in 0..m {
                ec_ap.push(pt);
                pt = c.add(pt, c.g, &mut ops);
            }
            let (s_ec, _) = ec_energy_stats(&c, &ec_ap, &mut ops, false);
            assert_eq!(s_ec.sumset_size, expected_sumset);
            assert_eq!(s_ec.energy_sum, expected_energy);
            assert_eq!(s_ec.max_nonzero_diff_mult, (m as u64) - 1);
        }
    }

    #[test]
    fn test_batch_ec_energy_matches_naive() {
        let mut rng = SplitMix64::new(12345);
        let mut used = HashSet::new();
        let c = generate_prime_order_curve(12, 2000, &mut rng, &mut used);
        let fb = build_factor_base(&c, "small_x", 32);
        let mut ops = FieldOps::default();
        let (stats, _) = ec_energy_stats(&c, &fb, &mut ops, false);

        // Naive O(M^2) double loop cross-check
        let mut sum_counts: HashMap<u64, u64> = HashMap::new();
        let mut diff_counts: HashMap<u64, u64> = HashMap::new();
        let mut nops = FieldOps::default();
        for &p1 in &fb {
            for &p2 in &fb {
                let s = c.add(p1, p2, &mut nops).pack();
                *sum_counts.entry(s).or_insert(0) += 1;
                let d = c.sub(p1, p2, &mut nops).pack();
                *diff_counts.entry(d).or_insert(0) += 1;
            }
        }
        let naive_e_sum: u64 = sum_counts.values().map(|&v| v * v).sum();
        let naive_e_diff: u64 = diff_counts.values().map(|&v| v * v).sum();
        assert_eq!(stats.sumset_size, sum_counts.len());
        assert_eq!(stats.diffset_size, diff_counts.len());
        assert_eq!(stats.energy_sum, naive_e_sum);
        assert_eq!(stats.energy_diff, naive_e_diff);
    }

    #[test]
    fn test_planted_bsg_recovery_and_cold_rho() {
        let mut rng = SplitMix64::new(77777);
        let mut used = HashSet::new();
        let c = generate_prime_order_curve(14, 8000, &mut rng, &mut used);
        let mut ops = FieldOps::default();

        // Plant 50% AP of size 64 inside M=128
        let k0 = rng.range_u64(1, c.n - 1);
        let mut cur = c.scalar_mul(k0, c.g, &mut ops);
        let mut planted = Vec::with_capacity(128);
        let mut seen = HashSet::new();
        for _ in 0..64 {
            planted.push(cur);
            seen.insert(cur.pack());
            cur = c.add(cur, c.g, &mut ops);
        }
        while planted.len() < 128 {
            let kr = rng.range_u64(1, c.n - 1);
            let pr = c.scalar_mul(kr, c.g, &mut ops);
            if seen.insert(pr.pack()) {
                planted.push(pr);
            }
        }
        rng.shuffle(&mut planted);

        let w = (c.n as f64).sqrt().floor() as u64;
        let k_true = rng.range_u64(1, w);
        let q = c.scalar_mul(k_true, c.g, &mut ops);
        let res = run_bsg_popular_diff_solver(&c, &planted, 32, q, w);
        assert!(res.verified);
        assert_eq!(res.recovered_k, Some(k_true));
        assert!(res.core_len >= 64);
        assert!(res.energy_ratio > 2.5);
        assert!(res.max_nonzero_diff_mult >= 63);

        // Cold Pollard rho check
        let k_cold = rng.range_u64(1, c.n - 1);
        let q_cold = c.scalar_mul(k_cold, c.g, &mut ops);
        let rho = pollard_rho_w16_neg(&c, q_cold, &mut rng);
        assert!(rho.verified);
        assert_eq!(rho.recovered_k, k_cold);
        assert!(rho.peak_bytes < 2048);
    }

    #[test]
    fn test_all_four_factor_bases_valid() {
        let mut rng = SplitMix64::new(314159);
        let mut used = HashSet::new();
        let c = generate_prime_order_curve(14, 8000, &mut rng, &mut used);
        for kind in ["small_x", "smooth_13", "qr_x", "low_hw"] {
            let fb = build_factor_base(&c, kind, 128);
            assert_eq!(fb.len(), 128);
            let uniq: HashSet<u64> = fb.iter().map(|pt| pt.pack()).collect();
            assert_eq!(uniq.len(), 128);
            for &pt in &fb {
                assert!(c.is_on_curve(pt));
            }
        }
    }
}
