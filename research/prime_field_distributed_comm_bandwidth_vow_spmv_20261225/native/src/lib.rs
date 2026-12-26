#![forbid(unsafe_code)]

use std::collections::HashMap;

pub const PACKET_BYTES: u64 = 24;
pub const ENTRY_BYTES: u64 = 24;
pub const FINV_WEIGHT: u64 = 30;
pub const VOW_WALK_WIDTH: usize = 16;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Shard Routing
// ============================================================================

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
        mix64(self.state)
    }

    #[inline]
    pub fn gen_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

#[inline]
pub fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

#[inline]
pub fn shard_of_key(key: u64, p_nodes: usize) -> usize {
    if p_nodes <= 1 {
        0
    } else {
        (mix64(key ^ 0xa5a5_5a5a_f0f0_0f0f) as usize) % p_nodes
    }
}

// ============================================================================
// 2. Exact Prime-Field Arithmetic & Primality Testing
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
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
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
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
    if a == 0 {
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
    let d = (n - 1) >> (n - 1).trailing_zeros();
    let s = (n - 1).trailing_zeros();
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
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

pub fn legendre(a: u64, p: u64) -> i8 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let e = mod_pow(r, (p - 1) >> 1, p);
    if e == 1 {
        1
    } else {
        -1
    }
}

pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let a = n % p;
    if a == 0 {
        return Some(0);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if (p & 3) == 3 {
        return Some(mod_pow(a, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, (q + 1) >> 1, p);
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
    if n == 0 {
        return 0;
    }
    let mut x = (n as f64).sqrt() as u64;
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    x
}

pub fn icbrt_ceil(n: u64) -> u64 {
    let mut x = (n as f64).cbrt().floor() as u64;
    while (x as u128) * (x as u128) * (x as u128) < (n as u128) {
        x += 1;
    }
    x
}

// ============================================================================
// 3. Short-Weierstrass Elliptic Curve E(F_p): y^2 = x^3 + a*x + b
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Pt {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Pt,
    pub bits: u32,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldCost {
    pub fmul: u64,
    pub finv: u64,
}

impl FieldCost {
    #[inline]
    pub fn ops30(&self) -> u64 {
        self.fmul + FINV_WEIGHT * self.finv
    }
}

impl Curve {
    #[inline]
    pub fn is_on_curve(&self, pt: Pt) -> bool {
        match pt {
            Pt::Inf => true,
            Pt::Aff(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let rhs = mod_add(
                    mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Pt) -> Pt {
        match pt {
            Pt::Inf => Pt::Inf,
            Pt::Aff(x, y) => {
                if y == 0 {
                    Pt::Aff(x, 0)
                } else {
                    Pt::Aff(x, self.p - y)
                }
            }
        }
    }

    #[inline]
    pub fn canonicalize(&self, pt: Pt) -> (Pt, bool) {
        match pt {
            Pt::Inf => (Pt::Inf, false),
            Pt::Aff(x, y) => {
                let half = self.p >> 1;
                if y > half {
                    (Pt::Aff(x, self.p - y), true)
                } else {
                    (Pt::Aff(x, y), false)
                }
            }
        }
    }

    #[inline]
    pub fn add_counted(&self, p1: Pt, p2: Pt, cost: &mut FieldCost) -> Pt {
        match (p1, p2) {
            (Pt::Inf, q) => q,
            (p, Pt::Inf) => p,
            (Pt::Aff(x1, y1), Pt::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Pt::Inf;
                    }
                    // Point doubling: 3*x1^2 + a / (2*y1): 1 sqr, 1 mul (3*x1^2? small const),
                    // 1 inv, 1 mul (lambda), 1 sqr (lambda^2), 1 mul (lambda*(x1-x3)) => 4 fmul + 1 finv
                    let x1_2 = mod_mul(x1, x1, self.p);
                    let num = mod_add(
                        mod_add(mod_add(x1_2, x1_2, self.p), x1_2, self.p),
                        self.a,
                        self.p,
                    );
                    let den = mod_add(y1, y1, self.p);
                    let inv = mod_inv(den, self.p).expect("nonzero 2y1");
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x1, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    cost.fmul += 4;
                    cost.finv += 1;
                    Pt::Aff(x3, y3)
                } else {
                    // Distinct addition: 1 inv + 3 fmul
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv = mod_inv(den, self.p).expect("nonzero x2-x1");
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    cost.fmul += 3;
                    cost.finv += 1;
                    Pt::Aff(x3, y3)
                }
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: Pt, p2: Pt) -> Pt {
        let mut c = FieldCost::default();
        self.add_counted(p1, p2, &mut c)
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Pt) -> Pt {
        let mut acc = Pt::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn scalar_mul_counted(&self, mut k: u64, mut base: Pt, cost: &mut FieldCost) -> Pt {
        let mut acc = Pt::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_counted(acc, base, cost);
            }
            base = self.add_counted(base, base, cost);
            k >>= 1;
        }
        acc
    }
}

/// Exact curve order via Hasse-interval BSGS on random curve points (verified exact by prime order check).
fn hasse_order_if_prime(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Pt)> {
    // Non-singular and j not in {0, 1728}: a != 0 and b != 0 and 4a^3 + 27b^2 != 0
    if a == 0 || b == 0 {
        return None;
    }
    let a3 = mod_mul(mod_mul(a, a, p), a, p);
    let b2 = mod_mul(b, b, p);
    let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
    if disc == 0 {
        return None;
    }
    let tmp_curve = Curve {
        p,
        a,
        b,
        n: 0,
        g: Pt::Inf,
        bits: 64 - p.leading_zeros(),
    };
    // Find a random point on the curve
    let mut pt = Pt::Inf;
    for _ in 0..64 {
        let x = rng.gen_range(p);
        let rhs = mod_add(
            mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(a, x, p), p),
            b,
            p,
        );
        if let Some(y) = mod_sqrt(rhs, p) {
            if y != 0 {
                pt = Pt::Aff(x, y);
                break;
            }
        }
    }
    if pt == Pt::Inf {
        return None;
    }

    let s = isqrt_u64(p);
    let two_s = 2 * s + 2;
    let lo = (p + 1).saturating_sub(two_s);
    let hi = p + 1 + two_s;
    let width = hi - lo + 1;
    let m = isqrt_u64(width) + 2;

    // Baby steps j*pt for j in 0..m
    let mut baby: HashMap<u64, Vec<(u64, u64)>> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Pt::Inf;
    for j in 0..m {
        match cur {
            Pt::Inf => baby.entry(u64::MAX).or_default().push((0, j)),
            Pt::Aff(x, y) => baby.entry(x).or_default().push((y, j)),
        }
        cur = tmp_curve.add(cur, pt);
    }

    let step = tmp_curve.scalar_mul(m, pt);
    let mut giant = tmp_curve.scalar_mul(lo, pt);
    let mut candidates = Vec::new();
    let max_i = (width / m) + 2;
    for i in 0..=max_i {
        let base_k = lo + i * m;
        match giant {
            Pt::Inf => {
                if let Some(list) = baby.get(&u64::MAX) {
                    for &(_, j) in list {
                        let k = base_k + j;
                        if k >= lo && k <= hi && !candidates.contains(&k) {
                            candidates.push(k);
                        }
                    }
                }
            }
            Pt::Aff(gx, gy) => {
                if let Some(list) = baby.get(&gx) {
                    for &(by, j) in list {
                        // giant + j*pt == O <=> giant == -j*pt <=> gy == p - by
                        if mod_add(gy, by, p) == 0 {
                            let k = base_k + j;
                            if k >= lo && k <= hi && !candidates.contains(&k) {
                                candidates.push(k);
                            }
                        }
                        // Also check giant - j*pt == O <=> gy == by
                        if gy == by && base_k >= j {
                            let k = base_k - j;
                            if k >= lo && k <= hi && !candidates.contains(&k) {
                                candidates.push(k);
                            }
                        }
                    }
                }
            }
        }
        giant = tmp_curve.add(giant, step);
    }

    // Must have a unique candidate order in the Hasse interval that is strictly prime
    let mut valid_primes = Vec::new();
    for k in candidates {
        if is_prime_u64(k) && tmp_curve.scalar_mul(k, pt) == Pt::Inf {
            valid_primes.push(k);
        }
    }
    if valid_primes.len() != 1 {
        return None;
    }
    let n = valid_primes[0];
    // Verify with a second independent point that [n]P2 == O and N != p (non-anomalous)
    if n == p {
        return None;
    }
    for _ in 0..32 {
        let x = rng.gen_range(p);
        let rhs = mod_add(
            mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(a, x, p), p),
            b,
            p,
        );
        if let Some(y) = mod_sqrt(rhs, p) {
            let p2 = Pt::Aff(x, y);
            if tmp_curve.scalar_mul(n, p2) != Pt::Inf {
                return None;
            }
            break;
        }
    }
    // Check exact bit length of N matches target bit length of p (or within same b)
    Some((n, pt))
}

pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    assert!((10..=28).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let span = lo;
    loop {
        let mut p = lo + (rng.gen_range(span) | 1);
        if p < lo {
            p += lo;
        }
        if !is_prime_u64(p) {
            continue;
        }
        for _ in 0..64 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if let Some((n, g)) = hasse_order_if_prime(p, a, b, rng) {
                let n_bits = 64 - n.leading_zeros();
                if n_bits == bits {
                    let c = Curve { p, a, b, n, g, bits };
                    debug_assert!(c.is_on_curve(g));
                    debug_assert_eq!(c.scalar_mul(n, g), Pt::Inf);
                    return c;
                }
            }
        }
    }
}

// ============================================================================
// 4. Unified Distributed Simulator Metrics
// ============================================================================

#[derive(Clone, Debug)]
pub struct SimMetrics {
    pub solver: &'static str,
    pub bits: u32,
    pub p_field: u64,
    pub n_order: u64,
    pub p_nodes: usize,
    pub verified: bool,
    pub k_secret: u64,
    pub k_rec: u64,
    pub ec_ops_total: u64,
    pub spmv_ops_total: u64,
    pub ops30_total: u64,
    pub t_par_ops30: u64,
    pub w_total_ops30: u64,
    pub t_par_steps: u64,
    pub m_agg_bytes: u64,
    pub msgs_total: u64,
    pub msgs_remote: u64,
    pub remote_frac: f64,
    pub b_net_bytes: u64,
    pub b_net_oneway_bytes: u64,
    pub mt_cost: f64,
    pub mw_cost: f64,
    pub dp_bits: u32,
    pub dp_stored: u64,
    pub fb_size: usize,
    pub active_dim: usize,
    pub spmv_iters: usize,
    pub spmv_nnz: usize,
    pub spmv_cross_frac: f64,
}

// ============================================================================
// 5. Solver 1: Distributed vOW Distinguished-Point Search (<-1>-Quotient, W=16)
// ============================================================================

pub fn vow_dp_bits(bits: u32, p_nodes: usize) -> u32 {
    let half = bits / 2;
    let log_p = p_nodes.trailing_zeros();
    // Van Oorschot-Wiener (1999) DP density: theta = 2^{-d} ~ P / sqrt(N),
    // capped at d <= floor(b/2) - 3 so 1/theta <= sqrt(N)/8 (self-cycle prob <= 1.6%).
    let cap = half.saturating_sub(3).max(2);
    half.saturating_sub(log_p).min(cap).max(2)
}

#[derive(Clone, Copy)]
struct WalkStep {
    pt: Pt,
    a: u64,
    b: u64,
}

#[derive(Clone, Copy)]
struct NodeWalk {
    pt: Pt,
    a: u64,
    b: u64,
    trail_len: u64,
    recent_x: [u64; 6],
    recent_pos: usize,
}

fn vow_step_cyclefree(
    curve: &Curve,
    pt: Pt,
    a: u64,
    b: u64,
    table: &[WalkStep; VOW_WALK_WIDTH],
    cost: &mut FieldCost,
) -> (Pt, u64, u64, u64) {
    let x = match pt {
        Pt::Inf => 0,
        Pt::Aff(xx, _) => xx,
    };
    let idx = (mix64(x ^ 0x1234_5678_9abc_def0) as usize) & (VOW_WALK_WIDTH - 1);
    // Mixed W=16 Teske/BKL <-1>-quotient walk: 3 doubling partitions + 13 adding partitions
    if idx < 3 {
        let dbl_raw = curve.add_counted(pt, pt, cost);
        let (dbl_canon, dbl_flip) = curve.canonicalize(dbl_raw);
        let mut da = mod_add(a, a, curve.n);
        let mut db = mod_add(b, b, curve.n);
        if dbl_flip {
            da = if da == 0 { 0 } else { curve.n - da };
            db = if db == 0 { 0 } else { curve.n - db };
        }
        return (dbl_canon, da, db, 1);
    }

    let step = table[idx];
    let raw_next = curve.add_counted(pt, step.pt, cost);
    let (next_canon, flipped) = curve.canonicalize(raw_next);
    let mut ec_used = 1u64;

    let mut na = mod_add(a, step.a, curve.n);
    let mut nb = mod_add(b, step.b, curve.n);
    if flipped {
        na = if na == 0 { 0 } else { curve.n - na };
        nb = if nb == 0 { 0 } else { curve.n - nb };
    }

    // Pure x-dependent 2-cycle elimination on <-1>-quotient
    if flipped {
        if let Pt::Aff(nx, _) = next_canon {
            let next_idx = (mix64(nx ^ 0x1234_5678_9abc_def0) as usize) & (VOW_WALK_WIDTH - 1);
            if next_idx == idx {
                let dbl_raw = curve.add_counted(pt, pt, cost);
                ec_used += 1;
                let (dbl_canon, dbl_flip) = curve.canonicalize(dbl_raw);
                let mut da = mod_add(a, a, curve.n);
                let mut db = mod_add(b, b, curve.n);
                if dbl_flip {
                    da = if da == 0 { 0 } else { curve.n - da };
                    db = if db == 0 { 0 } else { curve.n - db };
                }
                return (dbl_canon, da, db, ec_used);
            }
        }
    }

    (next_canon, na, nb, ec_used)
}

fn try_recover_from_collision(
    curve: &Curve,
    q: Pt,
    a1: u64,
    b1: u64,
    a2: u64,
    b2: u64,
) -> Option<u64> {
    // Check both (a1, b1) == +(a2, b2) and (a1, b1) == -(a2, b2) mod N
    let candidates = [
        (mod_sub(a1, a2, curve.n), mod_sub(b2, b1, curve.n)),
        (
            mod_add(a1, a2, curve.n),
            mod_sub(0, mod_add(b1, b2, curve.n), curve.n),
        ),
    ];
    for (num, den) in candidates {
        if den == 0 {
            continue;
        }
        if let Some(inv_den) = mod_inv(den, curve.n) {
            let k = mod_mul(num, inv_den, curve.n);
            if curve.scalar_mul(k, curve.g) == q {
                return Some(k);
            }
        }
    }
    None
}

pub fn run_dist_vow_dp(
    curve: &Curve,
    q: Pt,
    k_secret: u64,
    p_nodes: usize,
    seed: u64,
) -> SimMetrics {
    let mut rng = SplitMix64::new(seed);
    let d = vow_dp_bits(curve.bits, p_nodes);
    let dp_mask = (1u64 << d) - 1;
    let max_trail = 16u64 * (1u64 << d);

    // Precompute W=16 adding steps (O(1) shared walk specification)
    let mut table = [WalkStep {
        pt: Pt::Inf,
        a: 0,
        b: 0,
    }; VOW_WALK_WIDTH];
    for slot in &mut table {
        loop {
            let a = 1 + rng.gen_range(curve.n - 1);
            let b = 1 + rng.gen_range(curve.n - 1);
            let pt = curve.add(curve.scalar_mul(a, curve.g), curve.scalar_mul(b, q));
            if pt != Pt::Inf {
                let (cpt, flip) = curve.canonicalize(pt);
                let ca = if flip { curve.n - a } else { a };
                let cb = if flip { curve.n - b } else { b };
                *slot = WalkStep {
                    pt: cpt,
                    a: ca,
                    b: cb,
                };
                break;
            }
        }
    }

    let spawn_walk = |rng: &mut SplitMix64| -> NodeWalk {
        loop {
            let a = 1 + rng.gen_range(curve.n - 1);
            let b = 1 + rng.gen_range(curve.n - 1);
            let pt = curve.add(curve.scalar_mul(a, curve.g), curve.scalar_mul(b, q));
            if pt != Pt::Inf {
                let (cpt, flip) = curve.canonicalize(pt);
                let ca = if flip { curve.n - a } else { a };
                let cb = if flip { curve.n - b } else { b };
                return NodeWalk {
                    pt: cpt,
                    a: ca,
                    b: cb,
                    trail_len: 0,
                    recent_x: [u64::MAX; 6],
                    recent_pos: 0,
                };
            }
        }
    };

    let mut walks: Vec<NodeWalk> = (0..p_nodes).map(|_| spawn_walk(&mut rng)).collect();
    let mut shard_tables: Vec<HashMap<u64, (u64, u64)>> =
        (0..p_nodes).map(|_| HashMap::new()).collect();

    let mut node_ops30 = vec![0u64; p_nodes];
    let mut node_steps = vec![0u64; p_nodes];
    let mut ec_ops_total = 0u64;
    let mut msgs_total = 0u64;
    let mut msgs_remote = 0u64;
    let mut dp_stored = 0u64;
    let mut k_rec = 0u64;
    let mut solved = false;

    while !solved {
        for node_id in 0..p_nodes {
            let mut cost = FieldCost::default();
            let w = walks[node_id];
            let (npt, na, nb, ec_used) = vow_step_cyclefree(curve, w.pt, w.a, w.b, &table, &mut cost);
            node_ops30[node_id] += cost.ops30();
            node_steps[node_id] += ec_used;
            ec_ops_total += ec_used;

            if npt == Pt::Inf {
                walks[node_id] = spawn_walk(&mut rng);
                continue;
            }
            let nx = match npt {
                Pt::Aff(x, _) => x,
                Pt::Inf => unreachable!(),
            };

            let new_trail = w.trail_len + 1;
            if (nx & dp_mask) == 0 {
                // Distinguished point hit: route to owning shard
                let dst = shard_of_key(nx, p_nodes);
                msgs_total += 1;
                if dst != node_id {
                    msgs_remote += 1;
                }
                if let Some(&(a0, b0)) = shard_tables[dst].get(&nx) {
                    if let Some(k) = try_recover_from_collision(curve, q, na, nb, a0, b0) {
                        k_rec = k;
                        solved = true;
                        break;
                    } else {
                        // Fruitless / same-trail collision: restart this node cleanly
                        walks[node_id] = spawn_walk(&mut rng);
                        continue;
                    }
                } else {
                    shard_tables[dst].insert(nx, (na, nb));
                    dp_stored += 1;
                    // Classic vOW Algorithm 1: after storing a DP, restart trail at a fresh random point
                    walks[node_id] = spawn_walk(&mut rng);
                }
            } else if new_trail >= max_trail || w.recent_x.contains(&nx) {
                // Fruitless short cycle (BKL 2010) or max trail exceeded: restart trail cleanly
                walks[node_id] = spawn_walk(&mut rng);
            } else {
                let mut rx = w.recent_x;
                rx[w.recent_pos] = nx;
                walks[node_id] = NodeWalk {
                    pt: npt,
                    a: na,
                    b: nb,
                    trail_len: new_trail,
                    recent_x: rx,
                    recent_pos: (w.recent_pos + 1) % 6,
                };
            }
        }
    }

    let verified = curve.scalar_mul(k_rec, curve.g) == q;
    let ops30_total: u64 = node_ops30.iter().sum();
    let t_par_ops30: u64 = *node_ops30.iter().max().unwrap_or(&0);
    let w_total_ops30 = (p_nodes as u64) * t_par_ops30;
    let t_par_steps: u64 = *node_steps.iter().max().unwrap_or(&0);
    let m_agg_bytes = dp_stored.max(1) * ENTRY_BYTES;
    let b_net_bytes = msgs_remote * PACKET_BYTES;
    let remote_frac = if msgs_total > 0 {
        (msgs_remote as f64) / (msgs_total as f64)
    } else {
        0.0
    };

    SimMetrics {
        solver: "dist_vow_dp",
        bits: curve.bits,
        p_field: curve.p,
        n_order: curve.n,
        p_nodes,
        verified,
        k_secret,
        k_rec,
        ec_ops_total,
        spmv_ops_total: 0,
        ops30_total,
        t_par_ops30,
        w_total_ops30,
        t_par_steps,
        m_agg_bytes,
        msgs_total,
        msgs_remote,
        remote_frac,
        b_net_bytes,
        b_net_oneway_bytes: b_net_bytes,
        mt_cost: (m_agg_bytes as f64) * (t_par_ops30 as f64),
        mw_cost: (m_agg_bytes as f64) * (w_total_ops30 as f64),
        dp_bits: d,
        dp_stored,
        fb_size: 0,
        active_dim: 0,
        spmv_iters: 0,
        spmv_nnz: 0,
        spmv_cross_frac: 0.0,
    }
}

// ============================================================================
// 6. Solver 2: Distributed Sharded BSGS
// ============================================================================

pub fn run_dist_bsgs(curve: &Curve, q: Pt, k_secret: u64, p_nodes: usize) -> SimMetrics {
    let b_sz = isqrt_u64(curve.n - 1) + 1;
    let m_sz = curve.n.div_ceil(b_sz);

    let mut shard_tables: Vec<HashMap<u64, Vec<(u64, u64)>>> =
        (0..p_nodes).map(|_| HashMap::new()).collect();

    let mut p1_node_ops30 = vec![0u64; p_nodes];
    let mut p1_node_steps = vec![0u64; p_nodes];
    let mut ec_ops_total = 0u64;
    let mut msgs_total = 0u64;
    let mut msgs_remote = 0u64;
    let mut msgs_oneway_remote = 0u64;
    let mut baby_entries = 0u64;

    // Phase 1: Parallel baby-step generation across P nodes, sharded by hash(x) % P
    let stride_g = curve.scalar_mul(p_nodes as u64, curve.g);
    let mut node_cur: Vec<Pt> = Vec::with_capacity(p_nodes);
    let mut g_acc = curve.g;
    for node_id in 0..p_nodes {
        node_cur.push(g_acc);
        g_acc = curve.add(g_acc, curve.g);
        let mut j = (node_id as u64) + 1;
        let mut cur = node_cur[node_id];
        while j <= b_sz {
            if let Pt::Aff(x, y) = cur {
                let dst = shard_of_key(x, p_nodes);
                msgs_total += 1;
                if dst != node_id {
                    msgs_remote += 1;
                    msgs_oneway_remote += 1;
                }
                shard_tables[dst].entry(x).or_default().push((y, j));
                baby_entries += 1;
            }
            let mut cost = FieldCost::default();
            cur = curve.add_counted(cur, stride_g, &mut cost);
            p1_node_ops30[node_id] += cost.ops30();
            p1_node_steps[node_id] += 1;
            ec_ops_total += 1;
            j += p_nodes as u64;
        }
    }

    // Phase 2: Lockstep parallel giant steps across P nodes querying owning shard
    let neg_bg = curve.neg(curve.scalar_mul(b_sz, curve.g));
    let neg_pbg = curve.scalar_mul(p_nodes as u64, neg_bg);
    let mut giant_cur: Vec<Pt> = Vec::with_capacity(p_nodes);
    let mut cur_init = q;
    for _ in 0..p_nodes {
        giant_cur.push(cur_init);
        cur_init = curve.add(cur_init, neg_bg);
    }

    let mut p2_node_ops30 = vec![0u64; p_nodes];
    let mut p2_node_steps = vec![0u64; p_nodes];
    let mut k_rec = 0u64;
    let mut solved = false;
    let max_rounds = m_sz.div_ceil(p_nodes as u64) + 1;

    for round in 0..max_rounds {
        if solved {
            break;
        }
        for node_id in 0..p_nodes {
            let i = round * (p_nodes as u64) + (node_id as u64);
            if i >= m_sz {
                continue;
            }
            let cur = giant_cur[node_id];
            match cur {
                Pt::Inf => {
                    let k = (i * b_sz) % curve.n;
                    if curve.scalar_mul(k, curve.g) == q {
                        k_rec = k;
                        solved = true;
                        break;
                    }
                }
                Pt::Aff(gx, gy) => {
                    let dst = shard_of_key(gx, p_nodes);
                    // Synchronous RPC lookup: 1 request + 1 response packet
                    msgs_total += 2;
                    if dst != node_id {
                        msgs_remote += 2;
                        msgs_oneway_remote += 1;
                    }
                    if let Some(entries) = shard_tables[dst].get(&gx) {
                        for &(by, j) in entries {
                            if by == gy {
                                let k = (i * b_sz + j) % curve.n;
                                if curve.scalar_mul(k, curve.g) == q {
                                    k_rec = k;
                                    solved = true;
                                    break;
                                }
                            } else if mod_add(by, gy, curve.p) == 0 {
                                let k = mod_sub((i * b_sz) % curve.n, j % curve.n, curve.n);
                                if curve.scalar_mul(k, curve.g) == q {
                                    k_rec = k;
                                    solved = true;
                                    break;
                                }
                            }
                        }
                    }
                    if solved {
                        break;
                    }
                }
            }
            let mut cost = FieldCost::default();
            giant_cur[node_id] = curve.add_counted(cur, neg_pbg, &mut cost);
            p2_node_ops30[node_id] += cost.ops30();
            p2_node_steps[node_id] += 1;
            ec_ops_total += 1;
        }
    }

    let verified = curve.scalar_mul(k_rec, curve.g) == q;
    let ops30_total: u64 = p1_node_ops30.iter().sum::<u64>() + p2_node_ops30.iter().sum::<u64>();
    let t_par_ops30 = *p1_node_ops30.iter().max().unwrap_or(&0)
        + *p2_node_ops30.iter().max().unwrap_or(&0);
    let w_total_ops30 = (p_nodes as u64) * t_par_ops30;
    let t_par_steps = *p1_node_steps.iter().max().unwrap_or(&0)
        + *p2_node_steps.iter().max().unwrap_or(&0);
    let m_agg_bytes = baby_entries * ENTRY_BYTES;
    let b_net_bytes = msgs_remote * PACKET_BYTES;
    let b_net_oneway_bytes = msgs_oneway_remote * PACKET_BYTES;
    let remote_frac = if msgs_total > 0 {
        (msgs_remote as f64) / (msgs_total as f64)
    } else {
        0.0
    };

    SimMetrics {
        solver: "dist_bsgs",
        bits: curve.bits,
        p_field: curve.p,
        n_order: curve.n,
        p_nodes,
        verified,
        k_secret,
        k_rec,
        ec_ops_total,
        spmv_ops_total: 0,
        ops30_total,
        t_par_ops30,
        w_total_ops30,
        t_par_steps,
        m_agg_bytes,
        msgs_total,
        msgs_remote,
        remote_frac,
        b_net_bytes,
        b_net_oneway_bytes,
        mt_cost: (m_agg_bytes as f64) * (t_par_ops30 as f64),
        mw_cost: (m_agg_bytes as f64) * (w_total_ops30 as f64),
        dp_bits: 0,
        dp_stored: 0,
        fb_size: b_sz as usize,
        active_dim: 0,
        spmv_iters: 0,
        spmv_nnz: 0,
        spmv_cross_frac: 0.0,
    }
}

// ============================================================================
// 7. Solver 3: Distributed m=2 Prime-Field IC + P-Shard Sparse Wiedemann SpMV
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct Relation {
    i: usize,
    j: usize,
    s1: i8, // +1 or -1
    s2: i8, // +1 or -1
    a: u64,
    b: u64,
}

/// Signed-graphic matroid DSU: tracks spanning unicyclic components with unbalanced cycles.
/// Over F_N (N odd prime), any unicyclic component with cycle sign -1 has determinant +-2 != 0.
struct SignedDsu {
    parent: Vec<usize>,
    /// parity to parent: true means sign -1, false means sign +1
    par_neg: Vec<bool>,
    comp_size: Vec<usize>,
    has_odd_cycle: Vec<bool>,
    full_rank_verts: usize,
}

impl SignedDsu {
    fn new(n: usize) -> Self {
        Self {
            parent: (0..n).collect(),
            par_neg: vec![false; n],
            comp_size: vec![1; n],
            has_odd_cycle: vec![false; n],
            full_rank_verts: 0,
        }
    }

    fn find(&mut self, x: usize) -> (usize, bool) {
        if self.parent[x] == x {
            return (x, false);
        }
        let (r, pneg) = self.find(self.parent[x]);
        self.parent[x] = r;
        self.par_neg[x] ^= pneg;
        (r, self.par_neg[x])
    }

    /// Returns Ok(true) if edge is linearly independent and added to basis;
    /// Ok(false) if redundant inside a bipartite component;
    /// Err(()) if edge is linearly dependent on the full-rank union (valid closing relation!).
    fn try_add_edge(&mut self, u: usize, v: usize, s1: i8, s2: i8) -> Result<bool, ()> {
        let edge_neg = s1 == s2;
        if u == v {
            if !edge_neg {
                return Ok(false);
            }
            let (ru, _) = self.find(u);
            if self.has_odd_cycle[ru] {
                return Err(());
            } else {
                self.has_odd_cycle[ru] = true;
                self.full_rank_verts += self.comp_size[ru];
                return Ok(true);
            }
        }
        let (ru, nu) = self.find(u);
        let (rv, nv) = self.find(v);
        if ru != rv {
            if self.has_odd_cycle[ru] && self.has_odd_cycle[rv] {
                // Both components are already full rank: edge is dependent on their union!
                return Err(());
            }
            let added_full = if self.has_odd_cycle[ru] {
                self.comp_size[rv]
            } else if self.has_odd_cycle[rv] {
                self.comp_size[ru]
            } else {
                0
            };
            self.full_rank_verts += added_full;
            if self.comp_size[ru] < self.comp_size[rv] {
                self.parent[ru] = rv;
                self.par_neg[ru] = nu ^ nv ^ edge_neg;
                self.comp_size[rv] += self.comp_size[ru];
                self.has_odd_cycle[rv] |= self.has_odd_cycle[ru];
            } else {
                self.parent[rv] = ru;
                self.par_neg[rv] = nu ^ nv ^ edge_neg;
                self.comp_size[ru] += self.comp_size[rv];
                self.has_odd_cycle[ru] |= self.has_odd_cycle[rv];
            }
            Ok(true)
        } else {
            let unbalanced = nu ^ nv ^ edge_neg;
            if self.has_odd_cycle[ru] {
                Err(())
            } else if unbalanced {
                self.has_odd_cycle[ru] = true;
                self.full_rank_verts += self.comp_size[ru];
                Ok(true)
            } else {
                Ok(false)
            }
        }
    }
}

/// Montgomery batch inversion mod p for fast live relation harvesting.
fn batch_inv_mod(vals: &[u64], p: u64) -> Vec<u64> {
    let m = vals.len();
    if m == 0 {
        return Vec::new();
    }
    let mut pref = vec![1u64; m];
    let mut acc = 1u64;
    for i in 0..m {
        pref[i] = acc;
        if vals[i] != 0 {
            acc = mod_mul(acc, vals[i], p);
        }
    }
    let mut inv_acc = mod_inv(acc, p).expect("nonzero batch product");
    let mut out = vec![0u64; m];
    for i in (0..m).rev() {
        if vals[i] != 0 {
            out[i] = mod_mul(inv_acc, pref[i], p);
            inv_acc = mod_mul(inv_acc, vals[i], p);
        }
    }
    out
}

/// Berlekamp-Massey over F_N returning C = [1, c_1, ..., c_L] such that
/// sum_{j=0}^L C[j] * s[t - j] == 0 (mod N) for all t >= L.
pub fn berlekamp_massey_mod(s: &[u64], n_mod: u64) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l: usize = 0;
    let mut m: usize = 1;
    let mut b_disc: u64 = 1;

    for t in 0..s.len() {
        let mut d = s[t] % n_mod;
        for i in 1..=l {
            d = mod_add(d, mod_mul(c[i], s[t - i], n_mod), n_mod);
        }
        if d == 0 {
            m += 1;
        } else {
            let coef = mod_mul(d, mod_inv(b_disc, n_mod).expect("inv b_disc"), n_mod);
            let old_c = c.clone();
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for (idx, &bv) in b.iter().enumerate() {
                c[idx + m] = mod_sub(c[idx + m], mod_mul(coef, bv, n_mod), n_mod);
            }
            if 2 * l <= t {
                l = t + 1 - l;
                b = old_c;
                b_disc = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    c.truncate(l + 1);
    c
}

#[derive(Clone, Debug)]
struct CsrMatrix {
    n: usize,
    row_ptr: Vec<usize>,
    col_idx: Vec<usize>,
    vals: Vec<u64>,
}

impl CsrMatrix {
    fn nnz(&self) -> usize {
        self.vals.len()
    }

    /// Execute one P-shard distributed SpMV y = M * x (mod N), accounting exact per-shard
    /// work and exact cross-shard halo messages (24 B/msg) whenever col % P != row % P.
    fn spmv_distributed(
        &self,
        x: &[u64],
        n_mod: u64,
        p_nodes: usize,
        shard_ops_scratch: &mut [u64],
    ) -> (Vec<u64>, u64, u64, u64, u64) {
        for s in shard_ops_scratch.iter_mut() {
            *s = 0;
        }
        let mut y = vec![0u64; self.n];
        let mut total_ops = 0u64;
        let mut msgs_tot = 0u64;
        let mut msgs_rem = 0u64;
        for (r, yr) in y.iter_mut().enumerate().take(self.n) {
            let sr = r % p_nodes;
            let mut acc = 0u64;
            for k in self.row_ptr[r]..self.row_ptr[r + 1] {
                let c = self.col_idx[k];
                let v = self.vals[k];
                acc = mod_add(acc, mod_mul(v, x[c], n_mod), n_mod);
                shard_ops_scratch[sr] += 1;
                total_ops += 1;
                msgs_tot += 1;
                if (c % p_nodes) != sr {
                    msgs_rem += 1;
                }
            }
            *yr = acc;
        }
        let crit = *shard_ops_scratch.iter().max().unwrap_or(&0);
        (y, total_ops, crit, msgs_tot, msgs_rem)
    }
}

pub fn run_dist_ic_m2_spmv(
    curve: &Curve,
    q: Pt,
    k_secret: u64,
    p_nodes: usize,
    harvest_seed: u64,
    wiedemann_seed: u64,
) -> SimMetrics {
    let fb_target = ((4.0 * (curve.n as f64).cbrt()).ceil() as usize).max(32);

    // Build factor base of smallest fb_target canonical x-coordinates on E(F_p)
    let mut fb_pts: Vec<(u64, u64)> = Vec::with_capacity(fb_target);
    let mut fb_map: HashMap<u64, usize> = HashMap::with_capacity(fb_target * 2);
    for x in 0..curve.p {
        if fb_pts.len() >= fb_target {
            break;
        }
        let rhs = mod_add(
            mod_add(
                mod_mul(mod_mul(x, x, curve.p), x, curve.p),
                mod_mul(curve.a, x, curve.p),
                curve.p,
            ),
            curve.b,
            curve.p,
        );
        if let Some(y_raw) = mod_sqrt(rhs, curve.p) {
            if y_raw == 0 {
                continue;
            }
            let y = y_raw.min(curve.p - y_raw);
            let idx = fb_pts.len();
            fb_pts.push((x, y));
            fb_map.insert(x, idx);
        }
    }
    let fb_size = fb_pts.len();
    let target_comp = ((fb_size * 3) / 4).max(16);

    // Phase 1: Parallel relation harvesting across P nodes
    let mut node_rngs: Vec<SplitMix64> = (0..p_nodes)
        .map(|i| SplitMix64::new(harvest_seed ^ mix64((i as u64) + 1)))
        .collect();
    let mut p1_node_ops30 = vec![0u64; p_nodes];
    let mut p1_node_steps = vec![0u64; p_nodes];
    let mut ec_ops_total = 0u64;
    let mut msgs_total = 0u64;
    let mut msgs_remote = 0u64;

    let mut dsu = SignedDsu::new(fb_size);
    let mut basis_edges: Vec<Relation> = Vec::with_capacity(fb_size);
    let mut raw_relations_count = 0usize;

    let mut dens_scratch = vec![0u64; fb_size];

    let mut chosen_closing: Option<Relation> = None;

    // Each round, every node tests one random point R = a*G + b*Q against all fb_pts via batch inv
    while chosen_closing.is_none() {
        for node_id in 0..p_nodes {
            let a = 1 + node_rngs[node_id].gen_range(curve.n - 1);
            let b = 1 + node_rngs[node_id].gen_range(curve.n - 1);
            let r_pt = curve.add(curve.scalar_mul(a, curve.g), curve.scalar_mul(b, q));
            let (rx, ry) = match r_pt {
                Pt::Inf => continue,
                Pt::Aff(x, y) => (x, y),
            };

            for (i, &(px, _)) in fb_pts.iter().enumerate() {
                dens_scratch[i] = mod_sub(rx, px, curve.p);
            }
            let invs = batch_inv_mod(&dens_scratch, curve.p);

            let mut probes_done = 0u64;
            for (i, &(px, py)) in fb_pts.iter().enumerate() {
                probes_done += 1;
                if rx == px {
                    continue;
                }
                let neg_py = curve.p - py;
                let num = mod_sub(ry, neg_py, curve.p);
                let lam = mod_mul(num, invs[i], curve.p);
                let tx = mod_sub(mod_sub(mod_mul(lam, lam, curve.p), rx, curve.p), px, curve.p);
                if let Some(&j) = fb_map.get(&tx) {
                    let ty = mod_sub(
                        mod_mul(lam, mod_sub(rx, tx, curve.p), curve.p),
                        ry,
                        curve.p,
                    );
                    let s2 = if ty == fb_pts[j].1 {
                        1i8
                    } else if mod_add(ty, fb_pts[j].1, curve.p) == 0 {
                        -1i8
                    } else {
                        continue;
                    };
                    let rel = Relation {
                        i,
                        j,
                        s1: 1,
                        s2,
                        a,
                        b,
                    };
                    raw_relations_count += 1;
                    msgs_total += 1;
                    if node_id != 0 {
                        msgs_remote += 1;
                    }
                    match dsu.try_add_edge(rel.i, rel.j, rel.s1, rel.s2) {
                        Ok(true) => {
                            basis_edges.push(rel);
                        }
                        Ok(false) => {}
                        Err(()) => {
                            if dsu.full_rank_verts >= target_comp {
                                chosen_closing = Some(rel);
                            }
                        }
                    }
                    break;
                }
            }
            p1_node_ops30[node_id] += probes_done * (3 + FINV_WEIGHT);
            p1_node_steps[node_id] += probes_done;
            ec_ops_total += probes_done;

            if chosen_closing.is_some() {
                break;
            }
        }
    }

    let closing_rel = chosen_closing.expect("closing relation");

    // Relabel all vertices belonging to full-rank (unbalanced unicyclic) components to 0..n_dim
    let mut old_to_new: Vec<Option<usize>> = vec![None; fb_size];
    let mut n_dim = 0usize;
    for (v, slot) in old_to_new.iter_mut().enumerate().take(fb_size) {
        let (rv, _) = dsu.find(v);
        if dsu.has_odd_cycle[rv] {
            *slot = Some(n_dim);
            n_dim += 1;
        }
    }

    // Collect the exact n_dim basis edges belonging to full-rank components
    let mut active_rels: Vec<Relation> = Vec::with_capacity(n_dim);
    for rel in &basis_edges {
        let (ri, _) = dsu.find(rel.i);
        if dsu.has_odd_cycle[ri] {
            active_rels.push(*rel);
        }
    }
    assert_eq!(active_rels.len(), n_dim, "full-rank forest must have |E| == |V|");

    // Build c vector for closing relation in 0..n_dim
    let mut c_vec = vec![0u64; n_dim];
    let ci = old_to_new[closing_rel.i].expect("closing i in active");
    let cj = old_to_new[closing_rel.j].expect("closing j in active");
    let c_s1 = if closing_rel.s1 > 0 { 1 } else { curve.n - 1 };
    let c_s2 = if closing_rel.s2 > 0 { 1 } else { curve.n - 1 };
    c_vec[ci] = mod_add(c_vec[ci], c_s1, curve.n);
    c_vec[cj] = mod_add(c_vec[cj], c_s2, curve.n);

    // Build A^T adjacency lists: row v (vertex) has entries (edge_idx, coeff)
    let mut at_rows: Vec<Vec<(usize, u64)>> = vec![Vec::new(); n_dim];
    for (edge_idx, rel) in active_rels.iter().enumerate() {
        let vi = old_to_new[rel.i].expect("vi");
        let vj = old_to_new[rel.j].expect("vj");
        let v1 = if rel.s1 > 0 { 1 } else { curve.n - 1 };
        let v2 = if rel.s2 > 0 { 1 } else { curve.n - 1 };
        if vi == vj {
            at_rows[vi].push((edge_idx, mod_add(v1, v2, curve.n)));
        } else {
            at_rows[vi].push((edge_idx, v1));
            at_rows[vj].push((edge_idx, v2));
        }
    }

    // Phase 2: Distributed P-Shard Sparse Wiedemann SpMV mod N
    let mut w_rng = SplitMix64::new(wiedemann_seed);
    let mut spmv_ops_total = 0u64;
    let mut spmv_t_par_ops = 0u64;
    let mut spmv_iters_total = 0usize;
    let mut spmv_msgs_total = 0u64;
    let mut spmv_msgs_remote = 0u64;
    let mut shard_ops_scratch = vec![0u64; p_nodes];
    let mut u_sol = vec![0u64; n_dim];
    let mut csr_nnz = 0usize;

    for _attempt in 0..8 {
        // Random invertible diagonal left preconditioner D so M = D * A^T is nonderogatory
        let diag: Vec<u64> = (0..n_dim)
            .map(|_| 1 + w_rng.gen_range(curve.n - 1))
            .collect();
        let mut row_ptr = Vec::with_capacity(n_dim + 1);
        let mut col_idx = Vec::with_capacity(2 * n_dim);
        let mut vals = Vec::with_capacity(2 * n_dim);
        row_ptr.push(0);
        for (r, entries) in at_rows.iter().enumerate() {
            for &(col, val) in entries {
                col_idx.push(col);
                vals.push(mod_mul(diag[r], val, curve.n));
            }
            row_ptr.push(col_idx.len());
        }
        let m_csr = CsrMatrix {
            n: n_dim,
            row_ptr,
            col_idx,
            vals,
        };
        csr_nnz = m_csr.nnz();

        let y0: Vec<u64> = (0..n_dim)
            .map(|r| mod_mul(diag[r], c_vec[r], curve.n))
            .collect();
        let v_proj: Vec<u64> = (0..n_dim)
            .map(|_| 1 + w_rng.gen_range(curve.n - 1))
            .collect();

        // Pass 1: 2*n_dim Krylov SpMV iterations
        let mut seq = Vec::with_capacity(2 * n_dim);
        let mut y = y0.clone();
        for t in 0..(2 * n_dim) {
            let mut dot = 0u64;
            for r in 0..n_dim {
                dot = mod_add(dot, mod_mul(v_proj[r], y[r], curve.n), curve.n);
            }
            seq.push(dot);
            // Distributed scalar reduction for dot product across P shards
            if p_nodes > 1 {
                msgs_total += (p_nodes - 1) as u64;
                msgs_remote += (p_nodes - 1) as u64;
            }
            if t + 1 < 2 * n_dim {
                let (yn, ops, crit, mt, mr) =
                    m_csr.spmv_distributed(&y, curve.n, p_nodes, &mut shard_ops_scratch);
                y = yn;
                spmv_ops_total += ops;
                spmv_t_par_ops += crit;
                spmv_msgs_total += mt;
                spmv_msgs_remote += mr;
                msgs_total += mt;
                msgs_remote += mr;
                spmv_iters_total += 1;
            }
        }

        let poly = berlekamp_massey_mod(&seq, curve.n);
        let deg = poly.len() - 1;
        let c_last = poly[deg];
        if deg == 0 || c_last == 0 {
            continue;
        }

        // Pass 2: Horner evaluation u = -c_last^{-1} * sum_{j=0}^{deg-1} poly[j] * M^{deg-1-j} * y0
        let mut u: Vec<u64> = y0.iter().map(|&yv| mod_mul(poly[0], yv, curve.n)).collect();
        for &pj in poly.iter().take(deg).skip(1) {
            let (mu, ops, crit, mt, mr) =
                m_csr.spmv_distributed(&u, curve.n, p_nodes, &mut shard_ops_scratch);
            spmv_ops_total += ops;
            spmv_t_par_ops += crit;
            spmv_msgs_total += mt;
            spmv_msgs_remote += mr;
            msgs_total += mt;
            msgs_remote += mr;
            spmv_iters_total += 1;
            for r in 0..n_dim {
                u[r] = mod_add(mu[r], mod_mul(pj, y0[r], curve.n), curve.n);
            }
        }
        let neg_inv = mod_sub(0, mod_inv(c_last, curve.n).expect("inv c_last"), curve.n);
        for ur in &mut u {
            *ur = mod_mul(*ur, neg_inv, curve.n);
        }

        // Verify exact residual A^T * u == c (mod N)
        let mut ok = true;
        for (r, entries) in at_rows.iter().enumerate() {
            let mut acc = 0u64;
            for &(col, val) in entries {
                acc = mod_add(acc, mod_mul(val, u[col], curve.n), curve.n);
            }
            if acc != c_vec[r] {
                ok = false;
                break;
            }
        }
        if ok {
            u_sol = u;
            break;
        }
    }

    // Recover discrete log k_rec from (sum u_r * a_r - a_*) * G + (sum u_r * b_r - b_*) * Q == O
    let mut alpha = mod_sub(0, closing_rel.a % curve.n, curve.n);
    let mut beta = mod_sub(0, closing_rel.b % curve.n, curve.n);
    for (r, rel) in active_rels.iter().enumerate() {
        alpha = mod_add(alpha, mod_mul(u_sol[r], rel.a % curve.n, curve.n), curve.n);
        beta = mod_add(beta, mod_mul(u_sol[r], rel.b % curve.n, curve.n), curve.n);
    }
    let k_rec = if let Some(inv_b) = mod_inv(beta, curve.n) {
        mod_mul(mod_sub(0, alpha, curve.n), inv_b, curve.n)
    } else {
        0
    };
    let verified = curve.scalar_mul(k_rec, curve.g) == q;

    let p1_ops30_sum: u64 = p1_node_ops30.iter().sum();
    let p1_t_par_ops30: u64 = *p1_node_ops30.iter().max().unwrap_or(&0);
    let p1_t_par_steps: u64 = *p1_node_steps.iter().max().unwrap_or(&0);
    let ops30_total = p1_ops30_sum + spmv_ops_total;
    let t_par_ops30 = p1_t_par_ops30 + spmv_t_par_ops;
    let w_total_ops30 = (p_nodes as u64) * t_par_ops30;

    // Exact aggregate working-set RAM:
    // FB hash table (24 B/entry) + FB coords (16 B/pt) + harvested rels (32 B/rel)
    // + CSR matrix (16 B/nnz + 8 B/row) + Wiedemann/BM vectors (9 * n * 8 B)
    let m_agg_bytes = (fb_size as u64) * (ENTRY_BYTES + 16)
        + (raw_relations_count.max(n_dim) as u64) * 32
        + (csr_nnz as u64) * 16
        + (n_dim as u64) * 8
        + (n_dim as u64) * 9 * 8;
    let b_net_bytes = msgs_remote * PACKET_BYTES;
    let remote_frac = if msgs_total > 0 {
        (msgs_remote as f64) / (msgs_total as f64)
    } else {
        0.0
    };
    let spmv_cross_frac = if spmv_msgs_total > 0 {
        (spmv_msgs_remote as f64) / (spmv_msgs_total as f64)
    } else {
        0.0
    };

    SimMetrics {
        solver: "dist_ic_m2_spmv",
        bits: curve.bits,
        p_field: curve.p,
        n_order: curve.n,
        p_nodes,
        verified,
        k_secret,
        k_rec,
        ec_ops_total,
        spmv_ops_total,
        ops30_total,
        t_par_ops30,
        w_total_ops30,
        t_par_steps: p1_t_par_steps,
        m_agg_bytes,
        msgs_total,
        msgs_remote,
        remote_frac,
        b_net_bytes,
        b_net_oneway_bytes: b_net_bytes,
        mt_cost: (m_agg_bytes as f64) * (t_par_ops30 as f64),
        mw_cost: (m_agg_bytes as f64) * (w_total_ops30 as f64),
        dp_bits: 0,
        dp_stored: 0,
        fb_size,
        active_dim: n_dim,
        spmv_iters: spmv_iters_total,
        spmv_nnz: csr_nnz,
        spmv_cross_frac,
    }
}

// ============================================================================
// 8. Exact OLS Regression with 95% Student-t Confidence Intervals
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
    pub ci_low: f64,
    pub ci_high: f64,
}

fn t_crit_975(df: usize) -> f64 {
    match df {
        0 => 1.96,
        1 => 12.7062,
        2 => 4.3027,
        3 => 3.1824,
        4 => 2.7764,
        5 => 2.5706,
        6 => 2.4469,
        7 => 2.3646,
        8 => 2.3060,
        9 => 2.2622,
        10 => 2.2281,
        11 => 2.2010,
        12 => 2.1788,
        13 => 2.1604,
        14 => 2.1448,
        15 => 2.1314,
        16 => 2.1199,
        17 => 2.1098,
        18 => 2.1009,
        19 => 2.0930,
        20 => 2.0860,
        21..=25 => 2.0639,
        26..=30 => 2.0452,
        31..=40 => 2.0281,
        41..=60 => 2.0086,
        61..=120 => 1.9840,
        _ => 1.9600,
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 2);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let pred = intercept + slope * xs[i];
        let e = ys[i] - pred;
        sse += e * e;
    }
    let r2 = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let df = n.saturating_sub(2);
    let se_slope = if df > 0 && sxx > 0.0 {
        (sse / (df as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let t = t_crit_975(df);
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        se_slope,
        ci_low: slope - t * se_slope,
        ci_high: slope + t * se_slope,
    }
}

// ============================================================================
// 9. Panel 3: Cryptographic-Scale Extrapolation (64..256b, P = 2^20 Nodes)
// ============================================================================

#[derive(Clone, Debug)]
pub struct ExtrapRow {
    pub bits: u32,
    pub log2_p_nodes: f64,
    // All metrics in log2 units (ops30, bytes, byte*ops30)
    pub vow_opt_work_log2: f64,
    pub vow_opt_ram_log2: f64,
    pub vow_opt_bnet_log2: f64,
    pub vow_opt_mt_log2: f64,
    pub vow_fixed_d30_bnet_log2: f64,
    pub bsgs_work_log2: f64,
    pub bsgs_ram_log2: f64,
    pub bsgs_bnet_log2: f64,
    pub bsgs_mt_log2: f64,
    pub ic_n3_work_log2: f64,
    pub ic_n3_ram_log2: f64,
    pub ic_n3_bnet_random_log2: f64,
    pub ic_n3_bnet_2dmesh_log2: f64,
    pub ic_n3_mt_log2: f64,
    pub ic_n2_bnet_2dmesh_log2: f64,
    pub fp_star_lhalf_fb_log2: f64,
    pub fp_star_lhalf_spmv_bnet_log2: f64,
    pub fp_star_lhalf_below_sqrt_p_bits: f64,
    pub gap_ic2d_over_vow_opt_bits: f64,
    pub gap_ic2d_over_vow_d30_bits: f64,
    pub gap_bsgs_over_vow_opt_bnet_bits: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct CalibratedPrefactors {
    pub vow_work_c_log2: f64,
    pub vow_dp_per_p_log2: f64,
    pub bsgs_work_c_log2: f64,
    pub ic_work_c_log2: f64,
    pub ic_fb_c_log2: f64,
}

pub fn extrapolate_panel3(
    bit_lengths: &[u32],
    log2_p: f64,
    cal: CalibratedPrefactors,
) -> Vec<ExtrapRow> {
    let log2_pkt = (PACKET_BYTES as f64).log2();
    let log2_ent = (ENTRY_BYTES as f64).log2();
    let ln2 = std::f64::consts::LN_2;

    bit_lengths
        .iter()
        .map(|&b| {
            let bf = b as f64;
            let half_b = 0.5 * bf;

            // 1. E(F_p) dist_vow_dp (optimal memory-minimal theta = P / sqrt(N))
            let vow_opt_work = cal.vow_work_c_log2 + half_b;
            let vow_opt_tpar = vow_opt_work - log2_p;
            let vow_opt_dps = cal.vow_dp_per_p_log2 + log2_p;
            let vow_opt_ram = vow_opt_dps + log2_ent;
            let vow_opt_bnet = vow_opt_dps + log2_pkt;
            let vow_opt_mt = vow_opt_ram + vow_opt_tpar;

            // Fixed-theta vOW comparison (theta = 2^{-30}): B_net = 24 * theta * W_ec_ops
            // Note W_ec_ops ~ sqrt(pi*N/4) -> half_b - 0.174
            let vow_fixed_d30_bnet = (half_b - 0.174 - 30.0).max(0.0) + log2_pkt;

            // 2. E(F_p) dist_bsgs (sharded O(sqrt(N)) RAM & network)
            let bsgs_work = cal.bsgs_work_c_log2 + half_b;
            let bsgs_tpar = bsgs_work - log2_p;
            let bsgs_ram = half_b + log2_ent;
            // Baby inserts (sqrt(N)) + giant RPCs (sqrt(N)) = 2 * sqrt(N) packets
            let bsgs_bnet = half_b + 1.0 + log2_pkt;
            let bsgs_mt = bsgs_ram + bsgs_tpar;

            // 3. E(F_p) dist_ic_m2_spmv with |B| = c * N^{1/3}
            let ic_fb_log2 = cal.ic_fb_c_log2 + bf / 3.0;
            let ic_n3_work = cal.ic_work_c_log2 + bf;
            let ic_n3_tpar = ic_n3_work - log2_p;
            let ic_n3_ram = ic_fb_log2 + (144.0f64).log2(); // exact per-column IC RAM factor
            // Random-shard Wiedemann SpMV: 3*|B| iters * 2*|B| nnz = 6 * |B|^2 packets
            let ic_n3_bnet_rand = 2.0 * ic_fb_log2 + (6.0f64).log2() + log2_pkt;
            // Idealized 2D-mesh sqrt(P) x sqrt(P) SpMV: 3*|B| iters * 2*|B| / sqrt(P)
            let ic_n3_bnet_2d = 2.0 * ic_fb_log2 - 0.5 * log2_p + (6.0f64).log2() + log2_pkt;
            let ic_n3_mt = ic_n3_ram + ic_n3_tpar;
            // Also |B| = N^{1/2} (S_3-saturated FB) under 2D mesh:
            let ic_n2_bnet_2d = bf - 0.5 * log2_p + (6.0f64).log2() + log2_pkt;

            // 4. F_p^* distributed L_p[1/2, 1/sqrt(2)] index calculus + SpMV
            let ln_p = bf * ln2;
            let ln_ln_p = ln_p.ln();
            let l_half_exp = (ln_p * ln_ln_p).sqrt() / ln2;
            let fp_fb_log2 = l_half_exp / std::f64::consts::SQRT_2;
            // Sparse Wiedemann SpMV on F_p^* has row weight ~ log_2(p) => 2 * |B|^2 * log2(p) ops/msgs
            let fp_spmv_bnet_log2 = 2.0 * fp_fb_log2 + 1.0 + log2_pkt;

            ExtrapRow {
                bits: b,
                log2_p_nodes: log2_p,
                vow_opt_work_log2: vow_opt_work,
                vow_opt_ram_log2: vow_opt_ram,
                vow_opt_bnet_log2: vow_opt_bnet,
                vow_opt_mt_log2: vow_opt_mt,
                vow_fixed_d30_bnet_log2: vow_fixed_d30_bnet,
                bsgs_work_log2: bsgs_work,
                bsgs_ram_log2: bsgs_ram,
                bsgs_bnet_log2: bsgs_bnet,
                bsgs_mt_log2: bsgs_mt,
                ic_n3_work_log2: ic_n3_work,
                ic_n3_ram_log2: ic_n3_ram,
                ic_n3_bnet_random_log2: ic_n3_bnet_rand,
                ic_n3_bnet_2dmesh_log2: ic_n3_bnet_2d,
                ic_n3_mt_log2: ic_n3_mt,
                ic_n2_bnet_2dmesh_log2: ic_n2_bnet_2d,
                fp_star_lhalf_fb_log2: fp_fb_log2,
                fp_star_lhalf_spmv_bnet_log2: fp_spmv_bnet_log2,
                fp_star_lhalf_below_sqrt_p_bits: (half_b + log2_pkt) - fp_spmv_bnet_log2,
                gap_ic2d_over_vow_opt_bits: ic_n3_bnet_2d - vow_opt_bnet,
                gap_ic2d_over_vow_d30_bits: ic_n3_bnet_2d - vow_fixed_d30_bnet,
                gap_bsgs_over_vow_opt_bnet_bits: bsgs_bnet - vow_opt_bnet,
            }
        })
        .collect()
}

// ============================================================================
// 10. Unit Tests (Exactness, Parity, Work Conservation, 100% Recovery)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_curve_gen_and_group_law() {
        let mut rng = SplitMix64::new(0x1111_2222_3333_4444);
        for &bits in &[12u32, 14, 16, 18] {
            let c = generate_prime_order_curve(bits, &mut rng);
            assert!(is_prime_u64(c.p));
            assert!(is_prime_u64(c.n));
            assert!(c.is_on_curve(c.g));
            assert_eq!(c.scalar_mul(c.n, c.g), Pt::Inf);
            let k = 12345 % (c.n - 2) + 2;
            let q = c.scalar_mul(k, c.g);
            assert!(c.is_on_curve(q));
            assert_eq!(c.add(q, c.neg(q)), Pt::Inf);
        }
    }

    #[test]
    fn test_dist_vow_dp_recovery_and_work_conservation() {
        let mut rng = SplitMix64::new(0x5555_6666_7777_8888);
        let c = generate_prime_order_curve(16, &mut rng);
        let k = 2 + rng.gen_range(c.n - 3);
        let q = c.scalar_mul(k, c.g);
        for &p in &[1usize, 4, 16, 64] {
            let m = run_dist_vow_dp(&c, q, k, p, 0x9999 ^ (p as u64));
            assert!(m.verified, "vOW failed at P={p}");
            assert_eq!(m.k_rec, k);
            assert!(m.w_total_ops30 >= m.ops30_total);
            if p == 1 {
                assert_eq!(m.msgs_remote, 0);
                assert_eq!(m.b_net_bytes, 0);
            }
        }
    }

    #[test]
    fn test_dist_bsgs_recovery_and_remote_fraction() {
        let mut rng = SplitMix64::new(0xaaaa_bbbb_cccc_dddd);
        let c = generate_prime_order_curve(16, &mut rng);
        let k = 2 + rng.gen_range(c.n - 3);
        let q = c.scalar_mul(k, c.g);
        for &p in &[1usize, 4, 16, 64] {
            let m = run_dist_bsgs(&c, q, k, p);
            assert!(m.verified, "BSGS failed at P={p}");
            assert_eq!(m.k_rec, k);
            assert!(m.w_total_ops30 >= m.ops30_total);
            let expected_frac = ((p - 1) as f64) / (p as f64);
            assert!(
                (m.remote_frac - expected_frac).abs() < 0.08,
                "P={p} remote_frac={} expected={expected_frac}",
                m.remote_frac
            );
        }
    }

    #[test]
    fn test_dist_ic_m2_spmv_recovery_and_wiedemann_exactness() {
        let mut rng = SplitMix64::new(0x1357_2468_ace0_bdf1);
        for &bits in &[12u32, 14, 16] {
            let c = generate_prime_order_curve(bits, &mut rng);
            let k = 2 + rng.gen_range(c.n - 3);
            let q = c.scalar_mul(k, c.g);
            for &p in &[1usize, 4, 16] {
                let m = run_dist_ic_m2_spmv(&c, q, k, p, 0x2222 ^ (bits as u64), 0x3333 ^ (p as u64));
                assert!(m.verified, "IC+SpMV failed at bits={bits} P={p}");
                assert_eq!(m.k_rec, k);
                assert!(m.w_total_ops30 >= m.ops30_total);
                assert!(m.spmv_iters >= 2 * m.active_dim);
                if p == 1 {
                    assert_eq!(m.msgs_remote, 0);
                } else {
                    let expected = ((p - 1) as f64) / (p as f64);
                    assert!(
                        (m.spmv_cross_frac - expected).abs() < 0.08,
                        "bits={bits} P={p} spmv_cross_frac={} expected={expected}",
                        m.spmv_cross_frac
                    );
                }
            }
        }
    }

    #[test]
    fn test_berlekamp_massey_exact() {
        let p = 65537u64;
        // Sequence satisfying s_t = 3*s_{t-1} + 5*s_{t-2} (mod p)
        let mut s = vec![1u64, 2u64];
        for _ in 2..12 {
            let l = s.len();
            let next = mod_add(mod_mul(3, s[l - 1], p), mod_mul(5, s[l - 2], p), p);
            s.push(next);
        }
        let c = berlekamp_massey_mod(&s, p);
        assert_eq!(c.len(), 3);
        assert_eq!(c[0], 1);
        assert_eq!(c[1], p - 3);
        assert_eq!(c[2], p - 5);
    }

    #[test]
    fn test_panel3_extrapolation_separation() {
        let cal = CalibratedPrefactors {
            vow_work_c_log2: 5.8,
            vow_dp_per_p_log2: 1.5,
            bsgs_work_c_log2: 5.7,
            ic_work_c_log2: 5.2,
            ic_fb_c_log2: 2.0,
        };
        let rows = extrapolate_panel3(&[64, 128, 256], 20.0, cal);
        let r256 = &rows[2];
        assert!(r256.fp_star_lhalf_below_sqrt_p_bits > 50.0);
        assert!(r256.gap_ic2d_over_vow_opt_bits > 100.0);
        assert!(r256.gap_ic2d_over_vow_d30_bits > 50.0);
    }
}
