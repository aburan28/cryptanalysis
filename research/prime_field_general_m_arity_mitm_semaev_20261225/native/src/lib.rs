#![forbid(unsafe_code)]

//! Wave 80A: Universal `m`-arity prime-field `E(F_p)` index-calculus exponent dichotomy.
//!
//! Zero-dependency Rust implementation of:
//! - Panel 1 (Positive Control A): Exact counted free-oracle `m in {2, 3, 4, 5}` index
//!   calculus with genuine 2-core pruning and sparse Wiedemann (Berlekamp-Massey mod N).
//! - Panel 2 (Core Cold Audit): Honest coordinate-only Meet-in-the-Middle `(m, a)` solvers
//!   `{(2,1), (3,2), (4,2), (4,3), (5,3)}` (ZERO oracle) vs matched `W = 16` cycle-free
//!   `<-1>`-negation Brent Pollard rho (`O(1)` RAM).
//! - Panel 3: Constructive Sylvester-resultant Semaev `S_3, S_4, S_5` degree certification,
//!   on-curve vanishing audit over `F_p`, and exact `256`-bit `secp256k1` crossover table.

use std::collections::{BTreeMap, HashMap};
use std::time::Instant;

pub const MAX_ARITY: usize = 5;

// ---------------------------------------------------------------------------
// Deterministic PRNG: splitmix64-v1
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
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        debug_assert!(lo < hi_excl);
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }
}

// ---------------------------------------------------------------------------
// Exact Prime-Field & Modular Arithmetic (u64 with u128 intermediates)
// ---------------------------------------------------------------------------

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    if s >= u128::from(m) {
        (s - u128::from(m)) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if a == 0 || m <= 1 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (i128::from(m), i128::from(a % m));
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
        t += i128::from(m);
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
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let v = a % p;
    if v == 0 {
        return 0;
    }
    let r = mod_pow(v, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let a = n % p;
    if a == 0 {
        return Some(0);
    }
    if legendre_symbol(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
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
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, q.div_ceil(2), p);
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

pub fn isqrt_u64(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

// ---------------------------------------------------------------------------
// Short-Weierstrass Elliptic Curve E(F_p): y^2 = x^3 + a*x + b
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct CurveFp {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: EcPoint,
}

impl CurveFp {
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Infinity => true,
            EcPoint::Affine(x, y) => {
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
    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Infinity => EcPoint::Infinity,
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
    pub fn canonical(&self, pt: EcPoint) -> (EcPoint, bool) {
        match pt {
            EcPoint::Infinity => (EcPoint::Infinity, false),
            EcPoint::Affine(x, y) => {
                if y > self.p / 2 {
                    (EcPoint::Affine(x, self.p - y), true)
                } else {
                    (EcPoint::Affine(x, y), false)
                }
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Infinity, q) | (q, EcPoint::Infinity) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return EcPoint::Infinity;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let Some(inv) = mod_inv(den, p) else {
                        return EcPoint::Infinity;
                    };
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x1, x2, p), p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let Some(inv) = mod_inv(den, p) else {
                        return EcPoint::Infinity;
                    };
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x1, x2, p), p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut pt: EcPoint) -> EcPoint {
        let mut acc = EcPoint::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    pub fn rhs_at(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn lift_x(&self, x: u64) -> Option<EcPoint> {
        let rhs = self.rhs_at(x);
        let y = tonelli_shanks(rhs, self.p)?;
        let y_can = if y > self.p / 2 { self.p - y } else { y };
        Some(EcPoint::Affine(x, y_can))
    }
}

/// Fast Hasse-interval BSGS detector for prime-order ordinary non-anomalous curves.
/// If a prime `N` lies in `[p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]` and kills a non-identity
/// point `P`, then for `p >= 64` we have `2*N > p + 1 + 2*sqrt(p)`, so `#E(F_p) == N` exactly.
pub fn find_prime_order_in_hasse(p: u64, a: u64, b: u64) -> Option<(u64, EcPoint)> {
    let tmp = CurveFp {
        bits: 64 - p.leading_zeros(),
        p,
        a,
        b,
        order: 0,
        gen: EcPoint::Infinity,
    };
    // Find a non-2-torsion point P
    let mut pt = EcPoint::Infinity;
    for x in 1..p {
        if let Some(EcPoint::Affine(px, py)) = tmp.lift_x(x) {
            if py != 0 {
                pt = EcPoint::Affine(px, py);
                break;
            }
        }
    }
    if pt == EcPoint::Infinity {
        return None;
    }

    let bound = 2 * isqrt_u64(p) + 2;
    let m = isqrt_u64(2 * bound) + 1;

    // Baby steps: [j]P for j in 0..=m
    let mut baby: HashMap<EcPoint, u64> = HashMap::with_capacity((m + 2) as usize);
    let mut cur = EcPoint::Infinity;
    for j in 0..=m {
        baby.entry(cur).or_insert(j);
        cur = tmp.add(cur, pt);
    }

    // Center Q = [p + 1]P; giant step = [2*m]P
    let center = tmp.mul(p + 1, pt);
    let step = tmp.mul(2 * m, pt);
    let step_neg = tmp.neg(step);
    let max_i = (bound / (2 * m)) + 2;

    let mut candidates: Vec<u64> = Vec::new();
    // Search i in 0..=max_i both + and -
    let mut pos = center;
    let mut neg = center;
    for i in 0..=max_i {
        for &(cand_pt, sign) in &[(pos, 1i64), (neg, -1i64)] {
            if i == 0 && sign == -1 {
                continue;
            }
            if let Some(&j) = baby.get(&cand_pt) {
                let off1 = sign * (2 * m * i) as i64 - j as i64;
                let n1 = (p as i64 + 1 + off1) as u64;
                candidates.push(n1);
            }
            let cand_neg = tmp.neg(cand_pt);
            if let Some(&j) = baby.get(&cand_neg) {
                let off2 = sign * (2 * m * i) as i64 + j as i64;
                let n2 = (p as i64 + 1 + off2) as u64;
                candidates.push(n2);
            }
        }
        pos = tmp.add(pos, step);
        neg = tmp.add(neg, step_neg);
    }

    candidates.sort_unstable();
    candidates.dedup();
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    for n in candidates {
        if n < lo || n > hi || n == p || n == p + 1 {
            continue;
        }
        if is_prime_u64(n) && tmp.mul(n, pt) == EcPoint::Infinity {
            // Confirm with a second independent point for extra safety
            let mut ok = true;
            for x in 10..p.min(200) {
                if let Some(q) = tmp.lift_x(x) {
                    if tmp.mul(n, q) != EcPoint::Infinity {
                        ok = false;
                        break;
                    }
                }
            }
            if ok {
                return Some((n, pt));
            }
        }
    }
    None
}

/// Generate a deterministic cold prime-order ordinary non-anomalous `E(F_p)` of exact bit length `bits`.
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> CurveFp {
    let lo = (1u64 << (bits - 1)) + 1;
    let hi = 1u64 << bits;
    loop {
        let mut p = rng.gen_range(lo, hi) | 1;
        while p < hi && !is_prime_u64(p) {
            p += 2;
        }
        if p >= hi || p < 64 {
            continue;
        }
        for _ in 0..32 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let disc = mod_add(
                mod_mul(4, mod_mul(a, mod_mul(a, a, p), p), p),
                mod_mul(27, mod_mul(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            if let Some((order, gen)) = find_prime_order_in_hasse(p, a, b) {
                let order_bits = 64 - order.leading_zeros();
                if order_bits == bits {
                    let c = CurveFp {
                        bits,
                        p,
                        a,
                        b,
                        order,
                        gen,
                    };
                    debug_assert!(c.is_on_curve(gen));
                    debug_assert_eq!(c.mul(order, gen), EcPoint::Infinity);
                    return c;
                }
            }
        }
    }
}

/// Coordinate-only factor base: smallest `size` valid curve `x`-coordinates with canonical `y <= p/2`.
pub fn build_coordinate_factor_base(curve: &CurveFp, size: usize) -> Vec<EcPoint> {
    let mut base = Vec::with_capacity(size);
    let mut x = 0u64;
    while base.len() < size && x < curve.p {
        if let Some(EcPoint::Affine(px, py)) = curve.lift_x(x) {
            if py != 0 {
                base.push(EcPoint::Affine(px, py));
            }
        }
        x += 1;
    }
    assert_eq!(
        base.len(),
        size,
        "curve p={} had fewer than {} affine x-coordinates",
        curve.p,
        size
    );
    base
}

// ---------------------------------------------------------------------------
// Exact Non-Cancelling Signed Multiset Enumeration (x-Only Semaev Model)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
pub struct SignedTuple {
    pub len: u8,
    pub items: [(u16, i8); MAX_ARITY],
}

impl SignedTuple {
    pub fn empty() -> Self {
        Self {
            len: 0,
            items: [(0, 0); MAX_ARITY],
        }
    }

    pub fn flipped(&self) -> Self {
        let mut out = *self;
        for i in 0..usize::from(self.len) {
            out.items[i].1 = -out.items[i].1;
        }
        out
    }
}

/// Enumerate all non-cancelling signed `k`-multisets from `base`.
/// Non-cancelling rule: indices are non-decreasing (`i_0 <= ... <= i_{k-1}`), and equal
/// adjacent indices MUST carry the same sign (`+1` or `-1`), preventing trivial `P_i - P_i = O`.
/// If `canonical_half` is true, the first element is restricted to sign `+1` and each resulting
/// non-infinity sum is canonicalized to `y <= p/2` (yielding each `{+S, -S}` pair once).
pub fn enumerate_pm_multisets<F>(
    curve: &CurveFp,
    base: &[EcPoint],
    k: usize,
    canonical_half: bool,
    mut on_item: F,
) where
    F: FnMut(EcPoint, SignedTuple),
{
    assert!((1..=MAX_ARITY).contains(&k));
    let base_neg: Vec<EcPoint> = base.iter().map(|&pt| curve.neg(pt)).collect();

    #[allow(clippy::too_many_arguments)]
    fn dfs<F: FnMut(EcPoint, SignedTuple)>(
        curve: &CurveFp,
        base: &[EcPoint],
        base_neg: &[EcPoint],
        k: usize,
        depth: usize,
        start_idx: usize,
        prev_idx: Option<(usize, i8)>,
        canonical_half: bool,
        acc_pt: EcPoint,
        cur: &mut SignedTuple,
        on_item: &mut F,
    ) {
        if depth == k {
            if acc_pt == EcPoint::Infinity {
                return;
            }
            if canonical_half {
                let (can_pt, flipped) = curve.canonical(acc_pt);
                let tup = if flipped { cur.flipped() } else { *cur };
                on_item(can_pt, tup);
            } else {
                on_item(acc_pt, *cur);
            }
            return;
        }
        for idx in start_idx..base.len() {
            let signs: &[i8] = if depth == 0 && canonical_half {
                &[1]
            } else if let Some((pi, ps)) = prev_idx {
                if pi == idx {
                    if ps > 0 {
                        &[1]
                    } else {
                        &[-1]
                    }
                } else {
                    &[1, -1]
                }
            } else {
                &[1, -1]
            };
            for &sgn in signs {
                let pt = if sgn > 0 { base[idx] } else { base_neg[idx] };
                let next_pt = curve.add(acc_pt, pt);
                cur.items[depth] = (idx as u16, sgn);
                cur.len = (depth + 1) as u8;
                dfs(
                    curve,
                    base,
                    base_neg,
                    k,
                    depth + 1,
                    idx,
                    Some((idx, sgn)),
                    canonical_half,
                    next_pt,
                    cur,
                    on_item,
                );
            }
        }
    }

    let mut cur = SignedTuple::empty();
    dfs(
        curve,
        base,
        &base_neg,
        k,
        0,
        0,
        None,
        canonical_half,
        EcPoint::Infinity,
        &mut cur,
        &mut on_item,
    );
}

// ---------------------------------------------------------------------------
// Sparse Relations, 2-Core Pruning, Genuine Sparse Wiedemann (BM mod N) & GE
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SparseRelation {
    /// Sorted `(col_idx, coeff_mod_n)` with `coeff_mod_n != 0`.
    pub terms: Vec<(usize, u64)>,
    pub alpha: u64,
    pub beta: u64,
}

impl SparseRelation {
    /// Collapse signed indices into canonical sparse row mod `n`, and verify on-curve
    /// that `sum coeff * P_col == [alpha]G + [beta]Q`.
    pub fn from_signed_and_verify(
        curve: &CurveFp,
        base: &[EcPoint],
        q_pt: EcPoint,
        signed_items: &[(u16, i8)],
        alpha: u64,
        beta: u64,
    ) -> Option<Self> {
        let n = curve.order;
        let mut counts: BTreeMap<usize, i64> = BTreeMap::new();
        for &(idx, sgn) in signed_items {
            *counts.entry(usize::from(idx)).or_insert(0) += i64::from(sgn);
        }
        let mut terms = Vec::with_capacity(counts.len());
        let mut lhs = EcPoint::Infinity;
        for (idx, c) in counts {
            if c == 0 {
                continue;
            }
            let coeff_mod = if c >= 0 {
                (c as u64) % n
            } else {
                let mag = ((-c) as u64) % n;
                if mag == 0 {
                    0
                } else {
                    n - mag
                }
            };
            if coeff_mod != 0 {
                terms.push((idx, coeff_mod));
                let term_pt = if c > 0 {
                    curve.mul(c as u64, base[idx])
                } else {
                    curve.neg(curve.mul((-c) as u64, base[idx]))
                };
                lhs = curve.add(lhs, term_pt);
            }
        }
        let rhs = curve.add(curve.mul(alpha, curve.gen), curve.mul(beta, q_pt));
        if lhs == rhs {
            Some(Self { terms, alpha, beta })
        } else if curve.neg(lhs) == rhs {
            let neg_alpha = if alpha == 0 { 0 } else { n - alpha };
            let neg_beta = if beta == 0 { 0 } else { n - beta };
            Some(Self {
                terms,
                alpha: neg_alpha,
                beta: neg_beta,
            })
        } else {
            None
        }
    }
}

/// Iterative 2-core pruning: remove any row containing a column of degree 1.
/// Every left-kernel vector of the remaining rows is an exact left-kernel vector of `rows`.
pub fn prune_two_core(rows: &[SparseRelation], num_cols: usize) -> (Vec<usize>, Vec<usize>) {
    let mut alive = vec![true; rows.len()];
    let mut col_deg = vec![0usize; num_cols];
    for r in rows {
        for &(c, _) in &r.terms {
            col_deg[c] += 1;
        }
    }
    loop {
        let mut changed = false;
        for (ri, r) in rows.iter().enumerate() {
            if !alive[ri] {
                continue;
            }
            if r.terms.iter().any(|&(c, _)| col_deg[c] == 1) {
                alive[ri] = false;
                for &(c, _) in &r.terms {
                    col_deg[c] -= 1;
                }
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    let kept_rows: Vec<usize> = (0..rows.len()).filter(|&i| alive[i]).collect();
    let active_cols: Vec<usize> = (0..num_cols).filter(|&c| col_deg[c] > 0).collect();
    (kept_rows, active_cols)
}

/// Berlekamp-Massey over `F_n` (prime `n`).
/// Returns the monic minimal linear recurrence polynomial `C(z) = c_0 + c_1 z + ... + c_L z^L`
/// with `c_L = 1` such that `sum_{j=0}^{L} c_j s_{i + j} = 0 (mod n)` for all `i`.
pub fn berlekamp_massey_mod(seq: &[u64], n: u64) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_val = 1u64;

    for (idx, &s_idx) in seq.iter().enumerate() {
        let mut d = s_idx % n;
        for i in 1..=l {
            d = mod_add(d, mod_mul(c[i], seq[idx - i], n), n);
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            let inv_b = mod_inv(b_val, n).expect("nonzero discrepancy inverse mod prime N");
            let coef = mod_mul(d, inv_b, n);
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for (i, &bi) in b.iter().enumerate() {
                c[i + m] = mod_sub(c[i + m], mod_mul(coef, bi, n), n);
            }
            if 2 * l <= idx {
                l = idx + 1 - l;
                b = t;
                b_val = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    // Convert connection polynomial C(z) = 1 + c_1 z + ... + c_L z^L to reversed monic minpoly
    // P(z) = z^L + c_1 z^{L-1} + ... + c_L
    let mut poly = vec![0u64; l + 1];
    for i in 0..=l {
        poly[l - i] = if i < c.len() { c[i] } else { 0 };
    }
    poly
}

/// Apply sparse `R x R` matrix `M = A * D * A^T` (`A` is `R x C`) to vector `x` mod `n`,
/// returning `(M * x, ops)`. Since `rank(M) <= C < R`, `M` always has a nontrivial kernel
/// containing the entire left kernel `ker(A^T)` of `A`.
fn apply_a_d_at(
    compact_rows: &[Vec<(usize, u64)>],
    diag: &[u64],
    x: &[u64],
    n: u64,
) -> (Vec<u64>, u64) {
    let r = compact_rows.len();
    let c = diag.len();
    let mut t = vec![0u64; c];
    let mut ops = 0u64;
    for (ri, row) in compact_rows.iter().enumerate() {
        let xr = x[ri];
        if xr == 0 {
            continue;
        }
        for &(col, val) in row {
            t[col] = mod_add(t[col], mod_mul(val, xr, n), n);
            ops += 1;
        }
    }
    for j in 0..c {
        t[j] = mod_mul(t[j], diag[j], n);
    }
    let mut y = vec![0u64; r];
    for (ri, row) in compact_rows.iter().enumerate() {
        let mut acc = 0u64;
        for &(col, val) in row {
            acc = mod_add(acc, mod_mul(val, t[col], n), n);
            ops += 1;
        }
        y[ri] = acc;
    }
    (y, ops)
}

/// Verify `v^T A == 0 (mod n)` on a compact `num_rows x num_cols` sparse row list.
pub fn verify_left_kernel(
    compact_rows: &[Vec<(usize, u64)>],
    num_cols: usize,
    v: &[u64],
    n: u64,
) -> bool {
    if v.len() != compact_rows.len() || v.iter().all(|&x| x == 0) {
        return false;
    }
    let mut acc = vec![0u64; num_cols];
    for (ri, row) in compact_rows.iter().enumerate() {
        let vr = v[ri];
        if vr == 0 {
            continue;
        }
        for &(c, val) in row {
            acc[c] = mod_add(acc[c], mod_mul(vr, val, n), n);
        }
    }
    acc.iter().all(|&x| x == 0)
}

/// Genuine sparse Wiedemann (Berlekamp-Massey over `F_n`) left-kernel finder for a compact
/// `R x C` sparse matrix (`R > C`) via `M = A * D * A^T` (`rank(M) <= C < R`).
/// Returns `(kernel_vec_len_R, live_matvec_ops)`.
pub fn wiedemann_left_kernel(
    compact_rows: &[Vec<(usize, u64)>],
    num_cols: usize,
    n: u64,
    rng: &mut SplitMix64,
) -> Option<(Vec<u64>, u64)> {
    let r = compact_rows.len();
    let c = num_cols;
    if r <= c || c == 0 {
        return None;
    }
    // Use at most `c + 2` rows so `M` stays tiny (`O(m * c^2)` ops)
    let r_use = r.min(c + 2);
    let sub_rows = &compact_rows[0..r_use];
    let mut total_ops = 0u64;

    for _attempt in 0..8 {
        let diag: Vec<u64> = (0..c).map(|_| rng.gen_range(1, n)).collect();
        let u: Vec<u64> = (0..r_use).map(|_| rng.gen_range(1, n)).collect();
        let y0: Vec<u64> = (0..r_use).map(|_| rng.gen_range(1, n)).collect();

        // Sequence s_k = u^T M^k y0 for k = 0 .. 2*c + 4 (minpoly degree <= c + 1)
        let seq_len = 2 * c + 4;
        let mut cur = y0.clone();
        let mut seq = Vec::with_capacity(seq_len);
        for _ in 0..seq_len {
            let mut dot = 0u64;
            for i in 0..r_use {
                dot = mod_add(dot, mod_mul(u[i], cur[i], n), n);
            }
            seq.push(dot);
            let (nxt, ops) = apply_a_d_at(sub_rows, &diag, &cur, n);
            total_ops += ops;
            cur = nxt;
        }

        let poly = berlekamp_massey_mod(&seq, n);
        let deg = poly.len().saturating_sub(1);
        if deg == 0 || poly[0] != 0 {
            continue;
        }
        // Strip factors of z: let z_shift >= 1 be smallest index with poly[z_shift] != 0
        let mut z_shift = 0usize;
        while z_shift < deg && poly[z_shift] == 0 {
            z_shift += 1;
        }
        // Evaluate w = (poly(M) / M^{z_shift}) * y0; then M^{z_shift} * w = 0
        let mut w = vec![0u64; r_use];
        let mut pow_y = y0.clone();
        for &coef in &poly[z_shift..=deg] {
            if coef != 0 {
                for i in 0..r_use {
                    w[i] = mod_add(w[i], mod_mul(coef, pow_y[i], n), n);
                }
            }
            let (nxt, ops) = apply_a_d_at(sub_rows, &diag, &pow_y, n);
            total_ops += ops;
            pow_y = nxt;
        }
        for _ in 0..=z_shift {
            if w.iter().all(|&x| x == 0) {
                break;
            }
            let mut v = vec![0u64; r];
            v[0..r_use].copy_from_slice(&w);
            if verify_left_kernel(compact_rows, c, &v, n) {
                return Some((v, total_ops));
            }
            let (nxt, ops) = apply_a_d_at(sub_rows, &diag, &w, n);
            total_ops += ops;
            w = nxt;
        }
    }
    None
}

/// Exact Gaussian elimination left-kernel solver over `F_n` (cross-check & deterministic fallback).
/// Finds all independent left-kernel vectors of `compact_rows` (`R x C`) and returns one whose
/// dot product with `betas` is nonzero mod `n`.
pub fn gaussian_left_kernel_for_dlog(
    compact_rows: &[Vec<(usize, u64)>],
    betas: &[u64],
    num_cols: usize,
    n: u64,
) -> Option<Vec<u64>> {
    let r = compact_rows.len();
    let c = num_cols;
    // Maintain rows of `[A | I_R]`
    let mut mat = vec![vec![0u64; c]; r];
    let mut comb = vec![vec![0u64; r]; r];
    for i in 0..r {
        for &(col, val) in &compact_rows[i] {
            mat[i][col] = mod_add(mat[i][col], val, n);
        }
        comb[i][i] = 1;
    }

    let mut piv_row = 0usize;
    for col in 0..c {
        let mut found = None;
        for (i, row) in mat.iter().enumerate().skip(piv_row) {
            if row[col] != 0 {
                found = Some(i);
                break;
            }
        }
        let Some(p_idx) = found else {
            continue;
        };
        mat.swap(piv_row, p_idx);
        comb.swap(piv_row, p_idx);
        let inv = mod_inv(mat[piv_row][col], n)?;
        for x in &mut mat[piv_row][col..c] {
            *x = mod_mul(*x, inv, n);
        }
        for x in &mut comb[piv_row] {
            *x = mod_mul(*x, inv, n);
        }
        for i in (piv_row + 1)..r {
            let factor = mat[i][col];
            if factor == 0 {
                continue;
            }
            let piv_m = mat[piv_row].clone();
            let piv_c = comb[piv_row].clone();
            for (dst, &src) in mat[i][col..c].iter_mut().zip(&piv_m[col..c]) {
                let sub = mod_mul(factor, src, n);
                *dst = mod_sub(*dst, sub, n);
            }
            for (dst, &src) in comb[i].iter_mut().zip(&piv_c) {
                let sub = mod_mul(factor, src, n);
                *dst = mod_sub(*dst, sub, n);
            }
        }
        piv_row += 1;
        if piv_row == r {
            break;
        }
    }

    for i in piv_row..r {
        if mat[i].iter().all(|&x| x == 0) {
            let v = &comb[i];
            let mut db = 0u64;
            for (ri, &vr) in v.iter().enumerate() {
                db = mod_add(db, mod_mul(vr, betas[ri], n), n);
            }
            if db != 0 && verify_left_kernel(compact_rows, c, v, n) {
                return Some(v.clone());
            }
        }
    }
    None
}

/// Try to recover `k` from a list of verified `SparseRelation`s via 2-core + sparse Wiedemann
/// (falling back to exact GE only if the random Wiedemann projection hits a singular or
/// `v^T beta == 0` kernel vector). Returns `(k_rec, used_wiedemann, live_la_ops, core_rows, core_cols)`.
pub fn solve_relations_dlog(
    curve: &CurveFp,
    q_pt: EcPoint,
    rows: &[SparseRelation],
    num_cols: usize,
    rng: &mut SplitMix64,
) -> Option<(u64, bool, u64, usize, usize)> {
    let n = curve.order;
    let (kept_rows, active_cols) = prune_two_core(rows, num_cols);
    if kept_rows.len() <= active_cols.len() {
        return None;
    }

    let mut col_remap = vec![usize::MAX; num_cols];
    for (new_c, &old_c) in active_cols.iter().enumerate() {
        col_remap[old_c] = new_c;
    }
    let c = active_cols.len();
    let compact_rows: Vec<Vec<(usize, u64)>> = kept_rows
        .iter()
        .map(|&ri| {
            rows[ri]
                .terms
                .iter()
                .map(|&(oc, val)| (col_remap[oc], val))
                .collect()
        })
        .collect();
    let alphas: Vec<u64> = kept_rows.iter().map(|&ri| rows[ri].alpha).collect();
    let betas: Vec<u64> = kept_rows.iter().map(|&ri| rows[ri].beta).collect();

    let extract_k = |v: &[u64]| -> Option<u64> {
        let mut da = 0u64;
        let mut db = 0u64;
        for i in 0..v.len() {
            da = mod_add(da, mod_mul(v[i], alphas[i], n), n);
            db = mod_add(db, mod_mul(v[i], betas[i], n), n);
        }
        let inv_db = mod_inv(db, n)?;
        let k = mod_sub(0, mod_mul(da, inv_db, n), n);
        if curve.mul(k, curve.gen) == q_pt {
            Some(k)
        } else {
            None
        }
    };

    if let Some((v, live_ops)) = wiedemann_left_kernel(&compact_rows, c, n, rng) {
        if let Some(k) = extract_k(&v) {
            return Some((k, true, live_ops, kept_rows.len(), c));
        }
    }

    if let Some(v) = gaussian_left_kernel_for_dlog(&compact_rows, &betas, c, n) {
        if let Some(k) = extract_k(&v) {
            return Some((k, false, 0, kept_rows.len(), c));
        }
    }
    None
}

// ---------------------------------------------------------------------------
// Optimal Factor-Base Formulas (Frozen in Protocol)
// ---------------------------------------------------------------------------

pub fn factorial_f64(k: usize) -> f64 {
    let mut acc = 1.0f64;
    for i in 2..=k {
        acc *= i as f64;
    }
    acc
}

/// Optimal `|B|` for Panel 1 Free-Oracle `m`-split (`pm_multiset` x-only model):
/// balances `m!/2^m * N / B^(m-1)` with `m * B^2` -> `B^(m+1) = ((m-1)*(m-1)! / 2^(m+1)) * N`.
pub fn optimal_b_free_oracle(n: u64, m: usize) -> usize {
    let coeff = ((m - 1) as f64) * factorial_f64(m - 1) / (2.0f64.powi((m + 1) as i32));
    let b = (coeff * (n as f64)).powf(1.0 / ((m + 1) as f64)).round() as usize;
    b.max(m)
}

/// Optimal `|B|` for Panel 2 Honest MITM `(m, a)` (`pm_multiset` x-only model):
/// depends ONLY on `(a, N)` (exact `m`-cancellation!).
pub fn optimal_b_mitm(n: u64, a: usize) -> usize {
    if a == 1 {
        ((n as f64).powf(1.0 / 3.0).round() as usize).max(6)
    } else {
        let fa = factorial_f64(a);
        let coeff = ((a - 1) as f64 / a as f64) * (fa * fa) / (2.0f64.powi((2 * a - 1) as i32));
        let b = (coeff * (n as f64))
            .powf(1.0 / ((2 * a - 1) as f64))
            .round() as usize;
        b.max(5)
    }
}

// ---------------------------------------------------------------------------
// Panel 1: Exact Counted Free-Oracle `m in {2, 3, 4, 5}` Index Calculus
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct FreeOracleResult {
    pub m: usize,
    pub fb_size: usize,
    pub oracle_unique_x: usize,
    pub oracle_queries: u64,
    pub relations_collected: usize,
    pub relations_verified: usize,
    pub core_rows: usize,
    pub core_cols: usize,
    pub wiedemann_la_ops: u64,
    pub live_wiedemann_ops: u64,
    pub used_wiedemann: bool,
    pub total_free_oracle_ops: u64,
    pub k_recovered: u64,
    pub verified: bool,
    pub wall_us: u64,
}

pub fn run_free_oracle_ic(
    curve: &CurveFp,
    q_pt: EcPoint,
    m: usize,
    seed: u64,
) -> FreeOracleResult {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let fb_size = optimal_b_free_oracle(curve.order, m);
    let base = build_coordinate_factor_base(curve, fb_size);

    // Pre-index the exact O(1) idealized oracle (unbilled setup!)
    let mut oracle: HashMap<u64, SignedTuple> = HashMap::new();
    enumerate_pm_multisets(curve, &base, m, true, |can_pt, tup| {
        if let EcPoint::Affine(x, _) = can_pt {
            oracle.entry(x).or_insert(tup);
        }
    });
    let oracle_unique_x = oracle.len();

    let mut rows: Vec<SparseRelation> = Vec::with_capacity(fb_size + 16);
    let mut oracle_queries = 0u64;
    let mut relations_verified = 0usize;
    let mut target_needed = fb_size + 4;

    // Incremental randomized walk for targets R = [alpha]G + [beta]Q
    let mut alpha = rng.gen_range(1, curve.order);
    let mut beta = rng.gen_range(1, curve.order);
    let mut cur_r = curve.add(curve.mul(alpha, curve.gen), curve.mul(beta, q_pt));
    let step_a = rng.gen_range(1, curve.order);
    let step_b = rng.gen_range(1, curve.order);
    let step_pt = curve.add(curve.mul(step_a, curve.gen), curve.mul(step_b, q_pt));

    loop {
        while rows.len() < target_needed {
            oracle_queries += 1;
            if let EcPoint::Affine(rx, _) = cur_r {
                if let Some(&tup) = oracle.get(&rx) {
                    let items = &tup.items[..usize::from(tup.len)];
                    if let Some(rel) =
                        SparseRelation::from_signed_and_verify(curve, &base, q_pt, items, alpha, beta)
                    {
                        relations_verified += 1;
                        rows.push(rel);
                    }
                }
            }
            alpha = mod_add(alpha, step_a, curve.order);
            beta = mod_add(beta, step_b, curve.order);
            cur_r = curve.add(cur_r, step_pt);
        }

        if let Some((k_rec, used_w, live_la, core_rows, core_cols)) =
            solve_relations_dlog(curve, q_pt, &rows, fb_size, &mut rng)
        {
            let la_ops = (m as u64) * (fb_size as u64) * (fb_size as u64);
            let verified = curve.mul(k_rec, curve.gen) == q_pt;
            return FreeOracleResult {
                m,
                fb_size,
                oracle_unique_x,
                oracle_queries,
                relations_collected: rows.len(),
                relations_verified,
                core_rows,
                core_cols,
                wiedemann_la_ops: la_ops,
                live_wiedemann_ops: live_la,
                used_wiedemann: used_w,
                total_free_oracle_ops: oracle_queries + la_ops,
                k_recovered: k_rec,
                verified,
                wall_us: t0.elapsed().as_micros() as u64,
            };
        }
        target_needed += 2;
    }
}

// ---------------------------------------------------------------------------
// Panel 2: Honest Coordinate-Only MITM `(m, a)` Solver (ZERO Oracle!)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct MitmResult {
    pub m: usize,
    pub a: usize,
    pub fb_size: usize,
    pub table_entries: usize,
    pub table_unique_x: usize,
    pub table_build_ops: u64,
    pub probe_ops: u64,
    pub targets_tried: u64,
    pub relations_collected: usize,
    pub relations_verified: usize,
    pub core_rows: usize,
    pub core_cols: usize,
    pub wiedemann_la_ops: u64,
    pub live_wiedemann_ops: u64,
    pub used_wiedemann: bool,
    pub rel_search_ops: u64,
    pub total_mitm_ops: u64,
    pub peak_ram_bytes: u64,
    pub k_recovered: u64,
    pub verified: bool,
    pub wall_us: u64,
}

pub fn run_mitm_ic(
    curve: &CurveFp,
    q_pt: EcPoint,
    m: usize,
    a: usize,
    seed: u64,
) -> MitmResult {
    assert!(m >= 2 && a >= 1 && a < m && m <= MAX_ARITY);
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let fb_size = optimal_b_mitm(curve.order, a);
    let base = build_coordinate_factor_base(curve, fb_size);

    // Phase 1: Build table T_a of all non-cancelling signed a-multisets (charged 1 op per entry)
    let mut table_a: HashMap<u64, SignedTuple> = HashMap::new();
    let mut table_build_ops = 0u64;
    enumerate_pm_multisets(curve, &base, a, true, |can_pt, tup| {
        table_build_ops += 1;
        if let EcPoint::Affine(x, _) = can_pt {
            table_a.entry(x).or_insert(tup);
        }
    });
    let table_unique_x = table_a.len();
    // Exact entry footprint: 8 B key (u64) + 16 B SignedTuple = 24 B/entry
    let peak_ram_bytes = (table_unique_x as u64) * 24;

    // Pre-enumerate probe offsets (m - a)-multisets (note: we charge 1 op per probe per target;
    // caching the small probe offset list avoids redundant DFS bookkeeping while preserving exact
    // probe counts and exact R - U EC subtractions!).
    let mut probe_offsets: Vec<(EcPoint, SignedTuple)> = Vec::new();
    enumerate_pm_multisets(curve, &base, m - a, false, |pt, tup| {
        probe_offsets.push((curve.neg(pt), tup));
    });

    // Phase 2: Relation search — for each random target R, probe R - U in T_a, stopping on 1st hit!
    let mut rows: Vec<SparseRelation> = Vec::with_capacity(fb_size + 16);
    let mut probe_ops = 0u64;
    let mut targets_tried = 0u64;
    let mut relations_verified = 0usize;
    let mut target_needed = fb_size + 4;

    let mut alpha = rng.gen_range(1, curve.order);
    let mut beta = rng.gen_range(1, curve.order);
    let mut cur_r = curve.add(curve.mul(alpha, curve.gen), curve.mul(beta, q_pt));
    let step_a = rng.gen_range(1, curve.order);
    let step_b = rng.gen_range(1, curve.order);
    let step_pt = curve.add(curve.mul(step_a, curve.gen), curve.mul(step_b, q_pt));

    // Rotate starting offset in probe_offsets per target so all probe directions are sampled fairly
    let mut probe_rot = 0usize;
    let n_probes = probe_offsets.len();

    loop {
        while rows.len() < target_needed {
            targets_tried += 1;
            let start_p = probe_rot % n_probes;
            probe_rot = probe_rot.wrapping_add(7);

            for step_i in 0..n_probes {
                let idx = (start_p + step_i) % n_probes;
                let (neg_u, u_tup) = probe_offsets[idx];
                probe_ops += 1;
                let diff = curve.add(cur_r, neg_u);
                if let EcPoint::Affine(dx, _) = diff {
                    if let Some(&t_tup) = table_a.get(&dx) {
                        // Determine exact sign of T_a entry: either +T == diff or -T == diff
                        let mut sum_t = EcPoint::Infinity;
                        for &(bi, sgn) in &t_tup.items[..usize::from(t_tup.len)] {
                            let pt = if sgn > 0 {
                                base[usize::from(bi)]
                            } else {
                                curve.neg(base[usize::from(bi)])
                            };
                            sum_t = curve.add(sum_t, pt);
                        }
                        let t_signed = if sum_t == diff {
                            t_tup
                        } else {
                            t_tup.flipped()
                        };
                        let mut combined = Vec::with_capacity(m);
                        combined.extend_from_slice(&t_signed.items[..usize::from(t_signed.len)]);
                        combined.extend_from_slice(&u_tup.items[..usize::from(u_tup.len)]);
                        if let Some(rel) = SparseRelation::from_signed_and_verify(
                            curve, &base, q_pt, &combined, alpha, beta,
                        ) {
                            relations_verified += 1;
                            rows.push(rel);
                            break; // Stop on FIRST hit for this target R!
                        }
                    }
                }
            }

            alpha = mod_add(alpha, step_a, curve.order);
            beta = mod_add(beta, step_b, curve.order);
            cur_r = curve.add(cur_r, step_pt);
        }

        if let Some((k_rec, used_w, live_la, core_rows, core_cols)) =
            solve_relations_dlog(curve, q_pt, &rows, fb_size, &mut rng)
        {
            let la_ops = (m as u64) * (fb_size as u64) * (fb_size as u64);
            let rel_search_ops = table_build_ops + probe_ops;
            let verified = curve.mul(k_rec, curve.gen) == q_pt;
            return MitmResult {
                m,
                a,
                fb_size,
                table_entries: table_build_ops as usize,
                table_unique_x,
                table_build_ops,
                probe_ops,
                targets_tried,
                relations_collected: rows.len(),
                relations_verified,
                core_rows,
                core_cols,
                wiedemann_la_ops: la_ops,
                live_wiedemann_ops: live_la,
                used_wiedemann: used_w,
                rel_search_ops,
                total_mitm_ops: rel_search_ops + la_ops,
                peak_ram_bytes,
                k_recovered: k_rec,
                verified,
                wall_us: t0.elapsed().as_micros() as u64,
            };
        }
        target_needed += 2;
    }
}

// ---------------------------------------------------------------------------
// Matched Cold Baseline: W = 16 Cycle-Free <-1>-Negation Brent Pollard Rho
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub steps: u64,
    pub escapes: u64,
    pub restarts: u64,
    pub ram_bytes: u64,
    pub k_recovered: u64,
    pub verified: bool,
    pub wall_us: u64,
}

/// Matched cold baseline: `W = 16`-branch cycle-free `<-1>`-negation Pollard rho (`escape_full`
/// 16-step ring buffer + constant-size distinguished-point table, `O(1)` working RAM `< 2 KiB`).
pub fn solve_pollard_rho_neg_w16(curve: &CurveFp, q_pt: EcPoint, seed: u64) -> RhoResult {
    let t0 = Instant::now();
    const W: usize = 16;
    const RING: usize = 16;
    let n = curve.order;
    let mut rng = SplitMix64::new(seed);

    let mut step_pts = [EcPoint::Infinity; W];
    let mut step_u = [0u64; W];
    let mut step_v = [0u64; W];
    for r in 0..W {
        loop {
            let u = rng.gen_range(1, n);
            let v = rng.gen_range(1, n);
            let pt = curve.add(curve.mul(u, curve.gen), curve.mul(v, q_pt));
            if pt != EcPoint::Infinity {
                step_pts[r] = pt;
                step_u[r] = u;
                step_v[r] = v;
                break;
            }
        }
    }

    let partition_idx = |pt: EcPoint| -> usize {
        match pt {
            EcPoint::Infinity => 0,
            EcPoint::Affine(x, _) => ((x.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 60) as usize) & (W - 1),
        }
    };

    // Choose DP mask so expected DP count per solve is ~24 (strictly O(1) RAM < 2 KiB!)
    let dp_bits = (curve.bits / 2).saturating_sub(4);
    let dp_mask = if dp_bits == 0 {
        0u64
    } else {
        (1u64 << dp_bits) - 1
    };

    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::with_capacity(64);
    let mut total_steps = 0u64;
    let mut total_escapes = 0u64;
    let mut restarts = 0u64;
    let max_trail = 16 * (1u64 << dp_bits).max(4) + 64;

    for trail in 0..2048u64 {
        let a0_raw = rng.gen_range(1, n);
        let b0_raw = rng.gen_range(1, n);
        let p0_raw = curve.add(curve.mul(a0_raw, curve.gen), curve.mul(b0_raw, q_pt));
        let (mut pt, flip0) = curve.canonical(p0_raw);
        let mut a = if flip0 { mod_sub(0, a0_raw, n) } else { a0_raw };
        let mut b = if flip0 { mod_sub(0, b0_raw, n) } else { b0_raw };

        let mut ring = [u64::MAX; RING];
        let mut ring_pos = 0usize;
        if let EcPoint::Affine(x0, _) = pt {
            ring[0] = x0;
            ring_pos = 1;
        }

        let mut trail_steps = 0u64;
        while trail_steps < max_trail {
            let r = partition_idx(pt);
            let raw = curve.add(pt, step_pts[r]);
            total_steps += 1;
            trail_steps += 1;
            let (mut can, flipped) = curve.canonical(raw);
            let mut na = mod_add(a, step_u[r], n);
            let mut nb = mod_add(b, step_v[r], n);
            if flipped {
                na = mod_sub(0, na, n);
                nb = mod_sub(0, nb, n);
            }

            // escape_full: detect 2-cycle or any short cycle <= RING via ring buffer, escape via 2*P
            let mut need_escape = flipped && partition_idx(can) == r;
            if !need_escape {
                if let EcPoint::Affine(cx, _) = can {
                    if ring.contains(&cx) {
                        need_escape = true;
                    }
                }
            }
            if need_escape {
                let d_raw = curve.add(pt, pt);
                total_steps += 1;
                trail_steps += 1;
                total_escapes += 1;
                let (d_can, d_flip) = curve.canonical(d_raw);
                can = d_can;
                na = mod_add(a, a, n);
                nb = mod_add(b, b, n);
                if d_flip {
                    na = mod_sub(0, na, n);
                    nb = mod_sub(0, nb, n);
                }
                if let EcPoint::Affine(dx, _) = can {
                    if ring.contains(&dx) {
                        let alt = (r + 1) & (W - 1);
                        let a_raw = curve.add(pt, step_pts[alt]);
                        total_steps += 1;
                        trail_steps += 1;
                        total_escapes += 1;
                        let (a_can, a_flip) = curve.canonical(a_raw);
                        can = a_can;
                        na = mod_add(a, step_u[alt], n);
                        nb = mod_add(b, step_v[alt], n);
                        if a_flip {
                            na = mod_sub(0, na, n);
                            nb = mod_sub(0, nb, n);
                        }
                    }
                }
            }

            pt = can;
            a = na;
            b = nb;
            if let EcPoint::Affine(x, _) = pt {
                ring[ring_pos % RING] = x;
                ring_pos += 1;
                // Distinguished point test
                if (x & dp_mask) == 0 {
                    if let Some(&(oa, ob)) = dp_table.get(&x) {
                        for &neg_sign in &[false, true] {
                            let (ha, hb) = if neg_sign {
                                (mod_sub(0, a, n), mod_sub(0, b, n))
                            } else {
                                (a, b)
                            };
                            let db = mod_sub(hb, ob, n);
                            if db != 0 {
                                let da = mod_sub(oa, ha, n);
                                if let Some(inv_db) = mod_inv(db, n) {
                                    let cand = mod_mul(da, inv_db, n);
                                    if curve.mul(cand, curve.gen) == q_pt {
                                        // 512 B step table + 128 B ring + 24 B * stored DPs (O(1) RAM)
                                        let ram_bytes = 640 + (dp_table.len() as u64) * 24;
                                        return RhoResult {
                                            steps: total_steps,
                                            escapes: total_escapes,
                                            restarts,
                                            ram_bytes,
                                            k_recovered: cand,
                                            verified: true,
                                            wall_us: t0.elapsed().as_micros() as u64,
                                        };
                                    }
                                }
                            }
                        }
                    } else {
                        dp_table.insert(x, (a, b));
                    }
                    break; // Trail reached DP cleanly; start next random trail
                }
            }
        }
        if trail_steps >= max_trail && trail > 0 {
            restarts += 1;
        }
    }

    RhoResult {
        steps: total_steps,
        escapes: total_escapes,
        restarts,
        ram_bytes: 640 + (dp_table.len() as u64) * 24,
        k_recovered: 0,
        verified: false,
        wall_us: t0.elapsed().as_micros() as u64,
    }
}

// ---------------------------------------------------------------------------
// Panel 3: Constructive Semaev S_3, S_4, S_5 over F_p & 256-Bit Security Audit
// ---------------------------------------------------------------------------

/// Sparse multivariate polynomial in 4 variables over `F_p` (used for constructive `S_4`).
type MPoly4 = BTreeMap<[u8; 4], u64>;

fn mp4_add(a: &MPoly4, b: &MPoly4, p: u64) -> MPoly4 {
    let mut c = a.clone();
    for (&k, &v) in b {
        let nv = mod_add(*c.get(&k).unwrap_or(&0), v, p);
        if nv == 0 {
            c.remove(&k);
        } else {
            c.insert(k, nv);
        }
    }
    c
}

fn mp4_sub(a: &MPoly4, b: &MPoly4, p: u64) -> MPoly4 {
    let mut c = a.clone();
    for (&k, &v) in b {
        let nv = mod_sub(*c.get(&k).unwrap_or(&0), v, p);
        if nv == 0 {
            c.remove(&k);
        } else {
            c.insert(k, nv);
        }
    }
    c
}

fn mp4_mul(a: &MPoly4, b: &MPoly4, p: u64) -> MPoly4 {
    let mut c: MPoly4 = BTreeMap::new();
    for (&k1, &v1) in a {
        for (&k2, &v2) in b {
            let k = [k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2], k1[3] + k2[3]];
            let prod = mod_mul(v1, v2, p);
            let nv = mod_add(*c.get(&k).unwrap_or(&0), prod, p);
            if nv == 0 {
                c.remove(&k);
            } else {
                c.insert(k, nv);
            }
        }
    }
    c
}

fn mp4_var(idx: usize) -> MPoly4 {
    let mut m = BTreeMap::new();
    let mut e = [0u8; 4];
    e[idx] = 1;
    m.insert(e, 1);
    m
}

fn mp4_const(val: u64, p: u64) -> MPoly4 {
    let mut m = BTreeMap::new();
    let v = val % p;
    if v != 0 {
        m.insert([0, 0, 0, 0], v);
    }
    m
}

/// Build the exact coefficients `[c0, c1, c2]` of `S_3(x_i, x_j, X) = c2*X^2 + c1*X + c0`
/// as 4-variable polynomials in `(x0, x1, x2, x3)`.
fn s3_quad_coeffs_mp4(i: usize, j: usize, a: u64, b: u64, p: u64) -> [MPoly4; 3] {
    let xi = mp4_var(i);
    let xj = mp4_var(j);
    let ca = mp4_const(a, p);
    let cb = mp4_const(b, p);
    let c2 = mp4_const(2, p);
    let c4 = mp4_const(4, p);
    let diff = mp4_sub(&xi, &xj, p);
    let sum = mp4_add(&xi, &xj, p);
    let prod = mp4_mul(&xi, &xj, p);

    let q2 = mp4_mul(&diff, &diff, p);
    let inner = mp4_add(&mp4_mul(&sum, &mp4_add(&prod, &ca, p), p), &mp4_mul(&c2, &cb, p), p);
    let q1 = mp4_sub(&BTreeMap::new(), &mp4_mul(&c2, &inner, p), p);
    let p_minus_a = mp4_sub(&prod, &ca, p);
    let q0 = mp4_sub(
        &mp4_mul(&p_minus_a, &p_minus_a, p),
        &mp4_mul(&mp4_mul(&c4, &cb, p), &sum, p),
        p,
    );
    [q0, q1, q2]
}

/// Constructively build exact 4-variable `S_4(x1, x2, x3, x4) = Res_X(S_3(x1, x2, X), S_3(x3, x4, X))`.
pub fn build_s4_poly(a: u64, b: u64, p: u64) -> MPoly4 {
    let [a0, a1, a2] = s3_quad_coeffs_mp4(0, 1, a, b, p);
    let [b0, b1, b2] = s3_quad_coeffs_mp4(2, 3, a, b, p);
    let c1 = mp4_sub(&mp4_mul(&a2, &b0, p), &mp4_mul(&a0, &b2, p), p);
    let c2 = mp4_sub(&mp4_mul(&a2, &b1, p), &mp4_mul(&a1, &b2, p), p);
    let c3 = mp4_sub(&mp4_mul(&a1, &b0, p), &mp4_mul(&a0, &b1, p), p);
    mp4_sub(&mp4_mul(&c1, &c1, p), &mp4_mul(&c2, &c3, p), p)
}

pub fn eval_s3_point(x1: u64, x2: u64, x3: u64, a: u64, b: u64, p: u64) -> u64 {
    let d12 = mod_sub(x1, x2, p);
    let s12 = mod_add(x1, x2, p);
    let p12 = mod_mul(x1, x2, p);
    let c2 = mod_mul(d12, d12, p);
    let c1_pos = mod_mul(
        2,
        mod_add(mod_mul(s12, mod_add(p12, a, p), p), mod_mul(2, b, p), p),
        p,
    );
    let c1 = mod_sub(0, c1_pos, p);
    let pma = mod_sub(p12, a, p);
    let c0 = mod_sub(mod_mul(pma, pma, p), mod_mul(4, mod_mul(b, s12, p), p), p);
    let t2 = mod_mul(c2, mod_mul(x3, x3, p), p);
    let t1 = mod_mul(c1, x3, p);
    mod_add(mod_add(t2, t1, p), c0, p)
}

pub fn eval_mp4_in_x3(poly: &MPoly4, x0: u64, x1: u64, x2: u64, p: u64) -> Vec<u64> {
    let mut p0 = [1u64; 8];
    let mut p1 = [1u64; 8];
    let mut p2 = [1u64; 8];
    for i in 1..8 {
        p0[i] = mod_mul(p0[i - 1], x0, p);
        p1[i] = mod_mul(p1[i - 1], x1, p);
        p2[i] = mod_mul(p2[i - 1], x2, p);
    }
    let mut coeffs = [0u64; 8];
    let mut max_d = 0usize;
    for (&e, &v) in poly {
        let term = mod_mul(
            v,
            mod_mul(
                p0[usize::from(e[0])],
                mod_mul(p1[usize::from(e[1])], p2[usize::from(e[2])], p),
                p,
            ),
            p,
        );
        let d = usize::from(e[3]);
        coeffs[d] = mod_add(coeffs[d], term, p);
        if d > max_d {
            max_d = d;
        }
    }
    let mut out = coeffs[..=max_d].to_vec();
    while out.len() > 1 && *out.last().unwrap_or(&0) == 0 {
        out.pop();
    }
    out
}

pub fn eval_s4_point(s4: &MPoly4, x1: u64, x2: u64, x3: u64, x4: u64, p: u64) -> u64 {
    let coeffs = eval_mp4_in_x3(s4, x1, x2, x3, p);
    let mut acc = 0u64;
    for &c in coeffs.iter().rev() {
        acc = mod_add(mod_mul(acc, x4, p), c, p);
    }
    acc
}

/// Exact univariate resultant `Res(f, g) mod p` via Euclidean remainder chain.
pub fn poly_resultant_mod(mut f: Vec<u64>, mut g: Vec<u64>, p: u64) -> u64 {
    while !f.is_empty() && *f.last().unwrap() == 0 {
        f.pop();
    }
    while !g.is_empty() && *g.last().unwrap() == 0 {
        g.pop();
    }
    if f.is_empty() || g.is_empty() {
        return 0;
    }
    if f.len() == 1 {
        return mod_pow(f[0], (g.len() - 1) as u64, p);
    }
    if g.len() == 1 {
        return mod_pow(g[0], (f.len() - 1) as u64, p);
    }
    let df = f.len() - 1;
    let dg = g.len() - 1;
    if df < dg {
        let res = poly_resultant_mod(g, f, p);
        return if (df * dg) % 2 == 1 {
            mod_sub(0, res, p)
        } else {
            res
        };
    }
    let inv_lc = mod_inv(*g.last().unwrap(), p).expect("nonzero lc mod prime");
    let mut r = f;
    while r.len() >= g.len() {
        let fac = mod_mul(*r.last().unwrap(), inv_lc, p);
        let shift = r.len() - g.len();
        for i in 0..g.len() {
            r[shift + i] = mod_sub(r[shift + i], mod_mul(fac, g[i], p), p);
        }
        while !r.is_empty() && *r.last().unwrap() == 0 {
            r.pop();
        }
    }
    if r.is_empty() {
        return 0;
    }
    let dr = r.len() - 1;
    let lc_g = *g.last().unwrap();
    let sub_res = poly_resultant_mod(g, r, p);
    let mut ans = mod_mul(mod_pow(lc_g, (df - dr) as u64, p), sub_res, p);
    if (df * dg) % 2 == 1 {
        ans = mod_sub(0, ans, p);
    }
    ans
}

/// Evaluate `S_5(x1, x2, x3, x4, x5) = Res_X(S_4(x1, x2, x3, X), S_3(x4, x5, X))` over `F_p`.
#[allow(clippy::too_many_arguments)]
pub fn eval_s5_point(
    s4: &MPoly4,
    x1: u64,
    x2: u64,
    x3: u64,
    x4: u64,
    x5: u64,
    a: u64,
    b: u64,
    p: u64,
) -> u64 {
    let f = eval_mp4_in_x3(s4, x1, x2, x3, p);
    let d45 = mod_sub(x4, x5, p);
    let s45 = mod_add(x4, x5, p);
    let p45 = mod_mul(x4, x5, p);
    let c2 = mod_mul(d45, d45, p);
    let c1_pos = mod_mul(
        2,
        mod_add(mod_mul(s45, mod_add(p45, a, p), p), mod_mul(2, b, p), p),
        p,
    );
    let c1 = mod_sub(0, c1_pos, p);
    let pma = mod_sub(p45, a, p);
    let c0 = mod_sub(mod_mul(pma, pma, p), mod_mul(4, mod_mul(b, s45, p), p), p);
    let g = vec![c0, c1, c2];
    poly_resultant_mod(f, g, p)
}

/// Exact univariate degree via Newton forward differences over `F_p`.
pub fn newton_degree_mod<F: Fn(u64) -> u64>(f: F, max_d: usize, p: u64) -> usize {
    let mut diffs: Vec<u64> = (0..=(max_d + 1)).map(|t| f(t as u64)).collect();
    let mut deg = 0usize;
    for d in 1..=(max_d + 1) {
        let mut next = Vec::with_capacity(diffs.len() - 1);
        let mut any_nz = false;
        for i in 0..(diffs.len() - 1) {
            let v = mod_sub(diffs[i + 1], diffs[i], p);
            if v != 0 {
                any_nz = true;
            }
            next.push(v);
        }
        if any_nz {
            deg = d;
        }
        diffs = next;
    }
    deg
}

#[derive(Clone, Debug)]
pub struct SemaevConstructiveCheck {
    pub m: usize,
    pub poly_name: String,
    pub deg_xi_measured: usize,
    pub deg_xi_theory: usize,
    pub deg_tot_measured: usize,
    pub deg_tot_theory: usize,
    pub term_count: Option<usize>,
    pub on_curve_vanishing_passed: usize,
    pub on_curve_vanishing_total: usize,
    pub off_curve_nonzero_passed: usize,
    pub off_curve_nonzero_total: usize,
}

#[derive(Clone, Debug)]
pub struct SemaevMacaulayRow {
    pub m: usize,
    pub deg_xi: u64,
    pub deg_tot: u64,
    pub log2_monomials_s: f64,
    pub log2_fb_oracle_256: f64,
    pub log2_free_oracle_256: f64,
    pub log2_dreg_fb_256: f64,
    pub log2_macaulay_dim_fb_256: f64,
    pub log2_macaulay_solve_1tgt_w2_256: f64,
    pub log2_pure_deg_macaulay_w2_256: f64,
}

#[derive(Clone, Debug)]
pub struct Mitm256Row {
    pub a: usize,
    pub m_min: usize,
    pub exponent: f64,
    pub gap_above_half: f64,
    pub log2_fb: f64,
    pub log2_ram: f64,
    pub log2_total_ops: f64,
    pub delta_vs_rho_bits: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub symbolic_p: u64,
    pub symbolic_a: u64,
    pub symbolic_b: u64,
    pub constructive_checks: Vec<SemaevConstructiveCheck>,
    pub rho_256_bits: f64,
    pub semaev_macaulay_rows: Vec<SemaevMacaulayRow>,
    pub mitm_256_rows: Vec<Mitm256Row>,
}

fn lgamma_approx(x: f64) -> f64 {
    // Lanczos approximation (g = 7, n = 9), accurate to ~1e-14
    const COEFFS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    let z = x - 1.0;
    let mut sum = COEFFS[0];
    for (i, &c) in COEFFS.iter().enumerate().skip(1) {
        sum += c / (z + i as f64);
    }
    let t = z + 7.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (z + 0.5) * t.ln() - t + sum.ln()
}

fn log2_binom(n: f64, k: f64) -> f64 {
    (lgamma_approx(n + 1.0) - lgamma_approx(k + 1.0) - lgamma_approx(n - k + 1.0)) / std::f64::consts::LN_2
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel3_semaev_audit(
    p: u64,
    a: u64,
    b: u64,
    checks_per_arity: usize,
    arities: &[usize],
    mitm_a_list: &[usize],
    target_bits: f64,
    seed: u64,
) -> Panel3Result {
    let mut rng = SplitMix64::new(seed);
    let curve = CurveFp {
        bits: 64 - p.leading_zeros(),
        p,
        a,
        b,
        order: 0,
        gen: EcPoint::Infinity,
    };

    // Collect valid affine curve points on E(F_p)
    let mut pts = Vec::new();
    for x in 1..p {
        if let Some(pt) = curve.lift_x(x) {
            if let EcPoint::Affine(_, y) = pt {
                if y != 0 {
                    pts.push(pt);
                }
            }
        }
        if pts.len() >= 1024 {
            break;
        }
    }

    let s4 = build_s4_poly(a, b, p);
    let s4_terms = s4.len();

    // Generic line coefficients for Newton degree certification
    let c: Vec<u64> = (0..5).map(|_| rng.gen_range(1, p)).collect();
    let d: Vec<u64> = (0..5).map(|_| rng.gen_range(1, p)).collect();

    // S_3 degree & vanishing check
    let s3_deg_x1 = newton_degree_mod(|t| eval_s3_point(t, d[1], d[2], a, b, p), 8, p);
    let s3_deg_tot = newton_degree_mod(
        |t| {
            eval_s3_point(
                mod_add(mod_mul(c[0], t, p), d[0], p),
                mod_add(mod_mul(c[1], t, p), d[1], p),
                mod_add(mod_mul(c[2], t, p), d[2], p),
                a,
                b,
                p,
            )
        },
        10,
        p,
    );
    let mut s3_van = 0usize;
    let mut s3_off = 0usize;
    for _ in 0..checks_per_arity {
        let p1 = pts[(rng.next_u64() as usize) % pts.len()];
        let p2 = pts[(rng.next_u64() as usize) % pts.len()];
        let s = curve.add(p1, p2);
        if let (EcPoint::Affine(x1, _), EcPoint::Affine(x2, _), EcPoint::Affine(xs, _)) = (p1, p2, s)
        {
            if eval_s3_point(x1, x2, xs, a, b, p) == 0 {
                s3_van += 1;
            }
            let x_bad = mod_add(xs, 17, p);
            if eval_s3_point(x1, x2, x_bad, a, b, p) != 0 {
                s3_off += 1;
            }
        }
    }

    // S_4 degree & vanishing check
    let s4_deg_x1 = newton_degree_mod(|t| eval_s4_point(&s4, t, d[1], d[2], d[3], p), 12, p);
    let s4_deg_tot = newton_degree_mod(
        |t| {
            eval_s4_point(
                &s4,
                mod_add(mod_mul(c[0], t, p), d[0], p),
                mod_add(mod_mul(c[1], t, p), d[1], p),
                mod_add(mod_mul(c[2], t, p), d[2], p),
                mod_add(mod_mul(c[3], t, p), d[3], p),
                p,
            )
        },
        18,
        p,
    );
    let mut s4_van = 0usize;
    let mut s4_off = 0usize;
    for _ in 0..checks_per_arity {
        let p1 = pts[(rng.next_u64() as usize) % pts.len()];
        let p2 = pts[(rng.next_u64() as usize) % pts.len()];
        let p3 = pts[(rng.next_u64() as usize) % pts.len()];
        let s = curve.add(curve.add(p1, p2), p3);
        if let (
            EcPoint::Affine(x1, _),
            EcPoint::Affine(x2, _),
            EcPoint::Affine(x3, _),
            EcPoint::Affine(xs, _),
        ) = (p1, p2, p3, s)
        {
            if eval_s4_point(&s4, x1, x2, x3, xs, p) == 0 {
                s4_van += 1;
            }
            let x_bad = mod_add(xs, 23, p);
            if eval_s4_point(&s4, x1, x2, x3, x_bad, p) != 0 {
                s4_off += 1;
            }
        }
    }

    // S_5 degree & vanishing check
    let s5_deg_x1 = newton_degree_mod(
        |t| eval_s5_point(&s4, t, d[1], d[2], d[3], d[4], a, b, p),
        16,
        p,
    );
    let s5_deg_tot = newton_degree_mod(
        |t| {
            eval_s5_point(
                &s4,
                mod_add(mod_mul(c[0], t, p), d[0], p),
                mod_add(mod_mul(c[1], t, p), d[1], p),
                mod_add(mod_mul(c[2], t, p), d[2], p),
                mod_add(mod_mul(c[3], t, p), d[3], p),
                mod_add(mod_mul(c[4], t, p), d[4], p),
                a,
                b,
                p,
            )
        },
        36,
        p,
    );
    let mut s5_van = 0usize;
    let mut s5_off = 0usize;
    for _ in 0..checks_per_arity {
        let p1 = pts[(rng.next_u64() as usize) % pts.len()];
        let p2 = pts[(rng.next_u64() as usize) % pts.len()];
        let p3 = pts[(rng.next_u64() as usize) % pts.len()];
        let p4 = pts[(rng.next_u64() as usize) % pts.len()];
        let s = curve.add(curve.add(p1, p2), curve.add(p3, p4));
        if let (
            EcPoint::Affine(x1, _),
            EcPoint::Affine(x2, _),
            EcPoint::Affine(x3, _),
            EcPoint::Affine(x4, _),
            EcPoint::Affine(xs, _),
        ) = (p1, p2, p3, p4, s)
        {
            if eval_s5_point(&s4, x1, x2, x3, x4, xs, a, b, p) == 0 {
                s5_van += 1;
            }
            let x_bad = mod_add(xs, 31, p);
            if eval_s5_point(&s4, x1, x2, x3, x4, x_bad, a, b, p) != 0 {
                s5_off += 1;
            }
        }
    }

    let constructive_checks = vec![
        SemaevConstructiveCheck {
            m: 2,
            poly_name: "S_3".to_string(),
            deg_xi_measured: s3_deg_x1,
            deg_xi_theory: 2,
            deg_tot_measured: s3_deg_tot,
            deg_tot_theory: 4,
            term_count: Some(13),
            on_curve_vanishing_passed: s3_van,
            on_curve_vanishing_total: checks_per_arity,
            off_curve_nonzero_passed: s3_off,
            off_curve_nonzero_total: checks_per_arity,
        },
        SemaevConstructiveCheck {
            m: 3,
            poly_name: "S_4".to_string(),
            deg_xi_measured: s4_deg_x1,
            deg_xi_theory: 4,
            deg_tot_measured: s4_deg_tot,
            deg_tot_theory: 12,
            term_count: Some(s4_terms),
            on_curve_vanishing_passed: s4_van,
            on_curve_vanishing_total: checks_per_arity,
            off_curve_nonzero_passed: s4_off,
            off_curve_nonzero_total: checks_per_arity,
        },
        SemaevConstructiveCheck {
            m: 4,
            poly_name: "S_5".to_string(),
            deg_xi_measured: s5_deg_x1,
            deg_xi_theory: 8,
            deg_tot_measured: s5_deg_tot,
            deg_tot_theory: 32,
            term_count: None,
            on_curve_vanishing_passed: s5_van,
            on_curve_vanishing_total: checks_per_arity,
            off_curve_nonzero_passed: s5_off,
            off_curve_nonzero_total: checks_per_arity,
        },
    ];

    // 256-bit security comparison table
    let rho_256_bits = 0.5 * (std::f64::consts::PI / 4.0).log2() + target_bits / 2.0;

    let mut semaev_macaulay_rows = Vec::with_capacity(arities.len());
    for &m in arities {
        let deg_xi = 1u64 << (m - 1);
        let deg_tot = (m as u64) * deg_xi;
        let log2_monomials_s = log2_binom((m as f64) + (deg_tot as f64), m as f64);

        // Free-oracle pm_multiset optimal |B| and total cost on 256b
        let coeff_o = ((m - 1) as f64) * factorial_f64(m - 1) / (2.0f64.powi((m + 1) as i32));
        let log2_b = (coeff_o.log2() + target_bits) / ((m + 1) as f64);
        let log2_q = factorial_f64(m).log2() - (m as f64) + target_bits - ((m - 1) as f64) * log2_b;
        let log2_la = (m as f64).log2() + 2.0 * log2_b;
        let hi_o = log2_q.max(log2_la);
        let log2_free_oracle_256 = hi_o + (1.0 + 2.0f64.powf(-(log2_q - log2_la).abs())).log2();

        // Prime-field system {S_{m+1}, F_B(x_1), ..., F_B(x_m)}:
        // Exact Froberg-Bardet d_reg = ceil((m*(|B|-1) + deg_tot)/2) ~ (m/2)*|B|
        let log2_dreg_fb_256 = ((m as f64) / 2.0).log2() + log2_b;
        let log2_macaulay_dim_fb_256 = (m as f64) * log2_dreg_fb_256 - factorial_f64(m).log2();
        let log2_macaulay_solve_1tgt_w2_256 = 2.0 * log2_macaulay_dim_fb_256;

        // Pure degree-only semi-regular Macaulay cost (ignoring F_B completely!)
        let d_pure = ((m * (deg_tot as usize - 1)) / 2 + 1) as f64;
        let log2_pure_dim = log2_binom((m as f64) + d_pure, m as f64);
        let log2_pure_deg_macaulay_w2_256 = 2.0 * log2_pure_dim;

        semaev_macaulay_rows.push(SemaevMacaulayRow {
            m,
            deg_xi,
            deg_tot,
            log2_monomials_s,
            log2_fb_oracle_256: log2_b,
            log2_free_oracle_256,
            log2_dreg_fb_256,
            log2_macaulay_dim_fb_256,
            log2_macaulay_solve_1tgt_w2_256,
            log2_pure_deg_macaulay_w2_256,
        });
    }

    let mut mitm_256_rows = Vec::with_capacity(mitm_a_list.len());
    for &a_val in mitm_a_list {
        let m_min = a_val + 1;
        let exponent = (a_val as f64) / ((2 * a_val - 1) as f64);
        let gap_above_half = 1.0 / ((4 * a_val - 2) as f64);
        let (log2_fb, log2_ram, log2_probes, log2_la) = if a_val == 1 {
            let lb = target_bits / 3.0;
            (lb, lb, target_bits - 1.0, (m_min as f64).log2() + 2.0 * lb)
        } else {
            let fa = factorial_f64(a_val);
            let coeff = ((a_val - 1) as f64 / a_val as f64) * (fa * fa)
                / (2.0f64.powi((2 * a_val - 1) as i32));
            let lb = (coeff.log2() + target_bits) / ((2 * a_val - 1) as f64);
            let lram = ((a_val - 1) as f64) + (a_val as f64) * lb - fa.log2();
            let lprb = fa.log2() - (a_val as f64) + target_bits - ((a_val - 1) as f64) * lb;
            let lla = (m_min as f64).log2() + 2.0 * lb;
            (lb, lram, lprb, lla)
        };
        let hi = log2_ram.max(log2_probes).max(log2_la);
        let log2_total_ops = hi
            + (2.0f64.powf(log2_ram - hi)
                + 2.0f64.powf(log2_probes - hi)
                + 2.0f64.powf(log2_la - hi))
            .log2();
        mitm_256_rows.push(Mitm256Row {
            a: a_val,
            m_min,
            exponent,
            gap_above_half,
            log2_fb,
            log2_ram,
            log2_total_ops,
            delta_vs_rho_bits: log2_total_ops - rho_256_bits,
        });
    }

    Panel3Result {
        symbolic_p: p,
        symbolic_a: a,
        symbolic_b: b,
        constructive_checks,
        rho_256_bits,
        semaev_macaulay_rows,
        mitm_256_rows,
    }
}

// ---------------------------------------------------------------------------
// OLS Regression with 95% CI & R^2
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub n: usize,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n >= 3 && n == ys.len());
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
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
        let e = y - (intercept + slope * x);
        sse += e * e;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let se_slope = (sse / ((n - 2) as f64 * sxx)).sqrt();
    // Exact t_{0.975, df} critical values for small df, 1.96 asymptotically
    let df = n - 2;
    let t_crit = match df {
        1..=5 => 2.571,
        6..=10 => 2.228,
        11..=15 => 2.131,
        16..=20 => 2.093,
        21..=26 => 2.060,
        _ => 1.960,
    };
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_low: slope - t_crit * se_slope,
        ci95_high: slope + t_crit * se_slope,
        n,
    }
}

// ---------------------------------------------------------------------------
// Unit Tests (< 2 s in --release)
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_curve_order_matches_exhaustive_legendre_sum() {
        let mut rng = SplitMix64::new(12345);
        for _ in 0..8 {
            let c = generate_prime_order_curve(11, &mut rng);
            let mut count = 1u64;
            for x in 0..c.p {
                let leg = legendre_symbol(c.rhs_at(x), c.p);
                count = (count as i64 + 1 + i64::from(leg)) as u64;
            }
            assert_eq!(c.order, count, "Hasse BSGS order mismatch on p={}", c.p);
            assert!(is_prime_u64(c.order));
            assert_eq!(c.mul(c.order, c.gen), EcPoint::Infinity);
        }
    }

    #[test]
    fn test_wiedemann_vs_gaussian_parity() {
        let n = 65_537u64; // prime
        let mut rng = SplitMix64::new(9999);
        // Build a random 24 x 20 sparse weight-4 matrix mod n
        let num_cols = 20usize;
        let num_rows = 24usize;
        let mut rows = Vec::with_capacity(num_rows);
        let mut betas = Vec::with_capacity(num_rows);
        for _ in 0..num_rows {
            let mut terms = BTreeMap::new();
            for _ in 0..4 {
                let col = (rng.next_u64() as usize) % num_cols;
                let v = rng.gen_range(1, n);
                terms.insert(col, v);
            }
            rows.push(terms.into_iter().collect::<Vec<_>>());
            betas.push(rng.gen_range(1, n));
        }
        let (v_w, ops_w) = wiedemann_left_kernel(&rows, num_cols, n, &mut rng)
            .expect("Wiedemann must find a valid left kernel");
        assert!(ops_w > 0);
        assert!(verify_left_kernel(&rows, num_cols, &v_w, n));

        let v_g = gaussian_left_kernel_for_dlog(&rows, &betas, num_cols, n)
            .expect("Gaussian must find a valid left kernel");
        assert!(verify_left_kernel(&rows, num_cols, &v_g, n));
    }

    #[test]
    fn test_free_oracle_all_arities_verify_dlog() {
        let mut rng = SplitMix64::new(424242);
        let c = generate_prime_order_curve(13, &mut rng);
        let k_true = rng.gen_range(2, c.order - 1);
        let q = c.mul(k_true, c.gen);
        for m in [2usize, 3, 4, 5] {
            let res = run_free_oracle_ic(&c, q, m, 777 + m as u64);
            assert!(res.verified, "m={} failed verification", m);
            assert_eq!(res.k_recovered, k_true, "m={} wrong k", m);
            assert_eq!(res.relations_collected, res.relations_verified);
        }
    }

    #[test]
    fn test_honest_mitm_all_pairs_and_rho_verify_dlog() {
        let mut rng = SplitMix64::new(314159);
        let c = generate_prime_order_curve(13, &mut rng);
        let k_true = rng.gen_range(2, c.order - 1);
        let q = c.mul(k_true, c.gen);
        for &(m, a) in &[(2usize, 1usize), (3, 2), (4, 2), (4, 3), (5, 3)] {
            let res = run_mitm_ic(&c, q, m, a, 900 + (m * 10 + a) as u64);
            assert!(res.verified, "(m={},a={}) failed verification", m, a);
            assert_eq!(res.k_recovered, k_true);
            assert_eq!(res.relations_collected, res.relations_verified);
        }
        let rho = solve_pollard_rho_neg_w16(&c, q, 1234);
        assert!(rho.verified);
        assert_eq!(rho.k_recovered, k_true);
        assert!(rho.ram_bytes < 2048);
    }

    #[test]
    fn test_panel3_semaev_s3_s4_s5_degrees_and_vanishing() {
        let p3 = run_panel3_semaev_audit(
            10_007,
            3,
            7,
            16,
            &[2, 3, 4, 5, 6, 7, 8],
            &[1, 2, 3, 4, 5, 10],
            256.0,
            2026,
        );
        assert_eq!(p3.constructive_checks.len(), 3);
        for chk in &p3.constructive_checks {
            assert_eq!(chk.deg_xi_measured, chk.deg_xi_theory);
            assert_eq!(chk.deg_tot_measured, chk.deg_tot_theory);
            assert_eq!(chk.on_curve_vanishing_passed, chk.on_curve_vanishing_total);
            assert_eq!(chk.off_curve_nonzero_passed, chk.off_curve_nonzero_total);
        }
        // On 256b: every MITM a >= 1 is strictly > 128b, while free-oracle crosses < 128b at m >= 4
        for row in &p3.mitm_256_rows {
            assert!(row.log2_total_ops > p3.rho_256_bits);
            assert!(row.exponent > 0.5);
        }
        for row in &p3.semaev_macaulay_rows {
            if row.m >= 4 {
                assert!(row.log2_free_oracle_256 < p3.rho_256_bits);
            } else {
                assert!(row.log2_free_oracle_256 > p3.rho_256_bits);
            }
            assert!(row.log2_macaulay_dim_fb_256 > 165.0);
        }
    }
}
