#![forbid(unsafe_code)]

use std::collections::HashMap;

/// Deterministic SplitMix64 PRNG (`splitmix64-v1`).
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
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) + u128::from(b)) % u128::from(m)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    let a = a % m;
    let b = b % m;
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
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a % m);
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

pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let x = a % p;
    if x == 0 {
        return 0;
    }
    let r = mod_pow(x, (p - 1) >> 1, p);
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
        return Some(mod_pow(n, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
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

/// Deterministic Miller-Rabin primality test exact for all u64.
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
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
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

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
    pub two_g: Point,
}

impl Curve {
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        let ax = mod_mul(self.a, x, self.p);
        mod_add(mod_add(x3, ax, self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                x < self.p && y < self.p && mod_mul(y, y, self.p) == self.rhs(x)
            }
        }
    }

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

    pub fn double(&self, pt: Point) -> Point {
        let (x, y) = match pt {
            Point::Infinity => return Point::Infinity,
            Point::Affine(x, y) => (x, y),
        };
        if y == 0 {
            return Point::Infinity;
        }
        let num = mod_add(mod_mul(3, mod_mul(x, x, self.p), self.p), self.a, self.p);
        let den = mod_mul(2, y, self.p);
        let inv = match mod_inv(den, self.p) {
            Some(v) => v,
            None => return Point::Infinity,
        };
        let lam = mod_mul(num, inv, self.p);
        let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_mul(2, x, self.p), self.p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(x, x3, self.p), self.p), y, self.p);
        Point::Affine(x3, y3)
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let (x1, y1) = match p1 {
            Point::Infinity => return p2,
            Point::Affine(x, y) => (x, y),
        };
        let (x2, y2) = match p2 {
            Point::Infinity => return p1,
            Point::Affine(x, y) => (x, y),
        };
        if x1 == x2 {
            if mod_add(y1, y2, self.p) == 0 {
                return Point::Infinity;
            }
            return self.double(p1);
        }
        let num = mod_sub(y2, y1, self.p);
        let den = mod_sub(x2, x1, self.p);
        let inv = match mod_inv(den, self.p) {
            Some(v) => v,
            None => return Point::Infinity,
        };
        let lam = mod_mul(num, inv, self.p);
        let x3 = mod_sub(
            mod_sub(mod_mul(lam, lam, self.p), x1, self.p),
            x2,
            self.p,
        );
        let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
        Point::Affine(x3, y3)
    }

    pub fn sub(&self, p1: Point, p2: Point) -> Point {
        self.add(p1, self.neg(p2))
    }

    pub fn mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    /// Exact bit-length `b` such that `2^{b-1} <= N < 2^b`.
    pub fn order_bits(&self) -> u32 {
        64 - self.n.leading_zeros()
    }

    /// Exact Semaev 3rd summation polynomial `S_3(x1, x2, x3) mod p`.
    pub fn semaev_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let dx = mod_sub(x1, x2, p);
        let c2 = mod_mul(dx, dx, p);
        let s12 = mod_add(x1, x2, p);
        let p12 = mod_mul(x1, x2, p);
        let inner = mod_add(
            mod_mul(s12, mod_add(p12, self.a, p), p),
            mod_mul(2, self.b, p),
            p,
        );
        let c1 = mod_sub(0, mod_mul(2, inner, p), p);
        let d_a = mod_sub(p12, self.a, p);
        let c0 = mod_sub(
            mod_mul(d_a, d_a, p),
            mod_mul(4, mod_mul(self.b, s12, p), p),
            p,
        );
        let x3_2 = mod_mul(x3, x3, p);
        let t2 = mod_mul(c2, x3_2, p);
        let t1 = mod_mul(c1, x3, p);
        mod_add(mod_add(t2, t1, p), c0, p)
    }
}

/// Find the exact prime order of a candidate short-Weierstrass curve via Hasse-interval BSGS.
/// Returns `Some((n, g))` iff `#E(F_p) = n` is an odd prime `!= p` and `g` generates `E(F_p)`.
fn find_prime_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    let tmp = Curve {
        bits: 64 - p.leading_zeros(),
        p,
        a,
        b,
        n: 1,
        g: Point::Infinity,
        two_g: Point::Infinity,
    };
    let mut g = Point::Infinity;
    for _ in 0..64 {
        let x = rng.next_range(p);
        let rhs = tmp.rhs(x);
        if rhs == 0 {
            continue;
        }
        if let Some(y) = tonelli_shanks(rhs, p) {
            if y != 0 {
                g = Point::Affine(x, y);
                break;
            }
        }
    }
    if g == Point::Infinity {
        return None;
    }

    let bound = ((2.0 * (p as f64).sqrt()).ceil() as u64) + 2;
    let m = ((2.0 * (bound as f64)).sqrt().ceil() as u64).max(2);
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;

    let mut baby: HashMap<Point, u64> = HashMap::with_capacity((m + 1) as usize);
    let mut cur = Point::Infinity;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = tmp.add(cur, g);
    }
    let step = tmp.mul(m, g);
    let mut giant = tmp.mul(lo, g);
    let mut candidates = Vec::new();
    let max_i = (hi - lo) / m + 2;
    for i in 0..=max_i {
        let neg_giant = tmp.neg(giant);
        if let Some(&j) = baby.get(&neg_giant) {
            let ord = lo + i * m + j;
            if ord >= lo && ord <= hi && tmp.mul(ord, g) == Point::Infinity {
                candidates.push(ord);
            }
        }
        giant = tmp.add(giant, step);
    }
    candidates.sort_unstable();
    candidates.dedup();
    if candidates.len() != 1 {
        return None;
    }
    let n = candidates[0];
    if n <= 3 || n == p || (n & 1) == 0 || !is_prime_u64(n) {
        return None;
    }
    // Verify a second independent point also has order N (since 2N > p + 1 + 2*sqrt(p), order is unique).
    for _ in 0..32 {
        let x = rng.next_range(p);
        let rhs = tmp.rhs(x);
        if let Some(y) = tonelli_shanks(rhs, p) {
            if y != 0 {
                let h = Point::Affine(x, y);
                if tmp.mul(n, h) != Point::Infinity {
                    return None;
                }
                return Some((n, g));
            }
        }
    }
    None
}

/// Generate a deterministic prime-order curve `E(F_p)` with `p in [2^{bits-1}, 2^bits)`, `j not in {0, 1728}`.
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    assert!((10..=32).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand_p = (lo + rng.next_range(span)) | 1;
        if !is_prime_u64(cand_p) {
            continue;
        }
        for _ in 0..32 {
            let a = 1 + rng.next_range(cand_p - 1);
            let b = 1 + rng.next_range(cand_p - 1);
            let a3 = mod_mul(a, mod_mul(a, a, cand_p), cand_p);
            let b2 = mod_mul(b, b, cand_p);
            let disc = mod_add(mod_mul(4, a3, cand_p), mod_mul(27, b2, cand_p), cand_p);
            if disc == 0 {
                continue;
            }
            if let Some((n, g)) = find_prime_order_bsgs(cand_p, a, b, rng) {
                let mut c = Curve {
                    bits,
                    p: cand_p,
                    a,
                    b,
                    n,
                    g,
                    two_g: Point::Infinity,
                };
                c.two_g = c.double(g);
                assert_eq!(c.mul(n, g), Point::Infinity);
                return c;
            }
        }
    }
}

/// Type-system-sealed point & oracle module.
/// `TrackedPoint::scalar` is private: solvers outside this module CANNOT inspect `scalar`.
pub mod sealed_oracle {
    use super::{mod_add, mod_mul, mod_sub, Curve, Point, SplitMix64};

    #[derive(Clone, Copy, Debug)]
    pub struct TrackedPoint {
        pt: Point,
        scalar: u64,
    }

    impl TrackedPoint {
        pub fn infinity() -> Self {
            Self {
                pt: Point::Infinity,
                scalar: 0,
            }
        }

        pub fn generator(curve: &Curve) -> Self {
            Self {
                pt: curve.g,
                scalar: 1,
            }
        }

        pub fn target(curve: &Curve, secret_k: u64) -> Self {
            let k = secret_k % curve.n;
            Self {
                pt: curve.mul(k, curve.g),
                scalar: k,
            }
        }

        pub fn pt(&self) -> Point {
            self.pt
        }

        pub fn add(&self, other: &Self, curve: &Curve) -> Self {
            Self {
                pt: curve.add(self.pt, other.pt),
                scalar: mod_add(self.scalar, other.scalar, curve.n),
            }
        }

        pub fn sub(&self, other: &Self, curve: &Curve) -> Self {
            Self {
                pt: curve.sub(self.pt, other.pt),
                scalar: mod_sub(self.scalar, other.scalar, curve.n),
            }
        }

        pub fn double(&self, curve: &Curve) -> Self {
            Self {
                pt: curve.double(self.pt),
                scalar: mod_add(self.scalar, self.scalar, curve.n),
            }
        }

        pub fn mul(&self, s: u64, curve: &Curve) -> Self {
            Self {
                pt: curve.mul(s, self.pt),
                scalar: mod_mul(self.scalar, s % curve.n, curve.n),
            }
        }
    }

    pub trait BitOracle {
        fn query(&mut self, p: &TrackedPoint) -> bool;
        fn queries(&self) -> u64;
    }

    pub struct NoisyLsbOracle {
        p_err: f64,
        rng: SplitMix64,
        count: u64,
    }

    impl NoisyLsbOracle {
        pub fn new(p_err: f64, seed: u64) -> Self {
            Self {
                p_err,
                rng: SplitMix64::new(seed),
                count: 0,
            }
        }
    }

    impl BitOracle for NoisyLsbOracle {
        fn query(&mut self, p: &TrackedPoint) -> bool {
            self.count += 1;
            let truth = (p.scalar & 1) == 1;
            if self.p_err <= 0.0 {
                truth
            } else if self.rng.next_f64() < self.p_err {
                !truth
            } else {
                truth
            }
        }

        fn queries(&self) -> u64 {
            self.count
        }
    }

    pub struct NoisyMsbOracle {
        n: u64,
        p_err: f64,
        rng: SplitMix64,
        count: u64,
    }

    impl NoisyMsbOracle {
        pub fn new(n: u64, p_err: f64, seed: u64) -> Self {
            Self {
                n,
                p_err,
                rng: SplitMix64::new(seed),
                count: 0,
            }
        }
    }

    impl BitOracle for NoisyMsbOracle {
        fn query(&mut self, p: &TrackedPoint) -> bool {
            self.count += 1;
            let truth = u128::from(p.scalar) * 2 >= u128::from(self.n);
            if self.p_err <= 0.0 {
                truth
            } else if self.rng.next_f64() < self.p_err {
                !truth
            } else {
                truth
            }
        }

        fn queries(&self) -> u64 {
            self.count
        }
    }

    /// Deterministic noisy MSB oracle (same point always produces same noisy answer),
    /// used to verify circular-shift amplification on genuine deterministic bias.
    pub struct DeterministicNoisyMsbOracle {
        n: u64,
        p_err: f64,
        salt: u64,
        count: u64,
    }

    impl DeterministicNoisyMsbOracle {
        pub fn new(n: u64, p_err: f64, salt: u64) -> Self {
            Self {
                n,
                p_err,
                salt,
                count: 0,
            }
        }
    }

    impl BitOracle for DeterministicNoisyMsbOracle {
        fn query(&mut self, p: &TrackedPoint) -> bool {
            self.count += 1;
            let truth = u128::from(p.scalar) * 2 >= u128::from(self.n);
            let mut h = SplitMix64::new(p.scalar.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ self.salt);
            if h.next_f64() < self.p_err {
                !truth
            } else {
                truth
            }
        }

        fn queries(&self) -> u64 {
            self.count
        }
    }

    pub trait GlOracle {
        fn query_inner_prod(&mut self, r: u64) -> bool;
        fn queries(&self) -> u64;
    }

    pub struct NoisyGlOracle {
        secret_k: u64,
        p_err: f64,
        rng: SplitMix64,
        count: u64,
    }

    impl NoisyGlOracle {
        pub fn new(secret_k: u64, p_err: f64, seed: u64) -> Self {
            Self {
                secret_k,
                p_err,
                rng: SplitMix64::new(seed),
                count: 0,
            }
        }
    }

    impl GlOracle for NoisyGlOracle {
        fn query_inner_prod(&mut self, r: u64) -> bool {
            self.count += 1;
            let truth = ((self.secret_k & r).count_ones() & 1) == 1;
            if self.p_err <= 0.0 {
                truth
            } else if self.rng.next_f64() < self.p_err {
                !truth
            } else {
                truth
            }
        }

        fn queries(&self) -> u64 {
            self.count
        }
    }
}

use sealed_oracle::{BitOracle, GlOracle, TrackedPoint};

#[derive(Clone, Debug)]
pub struct ReductionResult {
    pub recovered: Option<u64>,
    pub verified: bool,
    pub queries: u64,
    pub group_ops: u64,
    pub attempts: u32,
}

fn sprt_threshold(bits: u32, eps: f64) -> i32 {
    if eps >= 0.499 {
        return 1;
    }
    let p = 0.5 + eps;
    let llr = (p / (1.0 - p)).ln();
    let target = (20.0 * f64::from(bits)).ln();
    (target / llr).ceil().max(2.0) as i32
}

/// Live noisy-oracle `LSB(k)` odd-`N` halving reduction with wrap-free random-shift SPRT voting.
/// Recovers all `b` bits of `k` sequentially using exact `inv2 = (N + 1) / 2` halving and verifies `[k_rec]G == Q`.
pub fn lsb_halving_reduction<O: BitOracle>(
    curve: &Curve,
    q_tracked: &TrackedPoint,
    eps: f64,
    oracle: &mut O,
    rng: &mut SplitMix64,
    max_attempts: u32,
) -> ReductionResult {
    let bits = curve.order_bits();
    let inv2 = (curve.n + 1) >> 1;
    let g_tr = TrackedPoint::generator(curve);
    let q0 = oracle.queries();
    let mut group_ops = 0u64;
    let base_t = sprt_threshold(bits, eps);
    let max_votes_per_bit = if eps >= 0.499 { 1u64 } else { 256u64 };
    let half_n = curve.n >> 1;

    for attempt in 0..max_attempts {
        let thresh = base_t + (attempt as i32) * 2;
        // Bit 0: SPRT on Q (no shift wrap hazard when randomized; on deterministic fallback we also test 1-b0).
        let mut diff0 = 0i32;
        for _ in 0..max_votes_per_bit {
            if oracle.query(q_tracked) {
                diff0 += 1;
            } else {
                diff0 -= 1;
            }
            if diff0.abs() >= thresh {
                break;
            }
        }
        let primary_b0 = if diff0 > 0 { 1u64 } else { 0u64 };
        let b0_order = if eps >= 0.499 {
            vec![primary_b0]
        } else {
            vec![primary_b0, 1 - primary_b0]
        };

        for b0 in b0_order {
            let mut acc = b0;
            let mut cur = if b0 == 1 {
                group_ops += 1;
                q_tracked.sub(&g_tr, curve)
            } else {
                *q_tracked
            };
            // Halve: P_1 = [inv2](Q - [b_0]G). Now k_1 < N / 2!
            cur = cur.mul(inv2, curve);
            group_ops += 1;

            for j in 1..bits {
                let bj = if eps >= 0.499 {
                    u64::from(oracle.query(&cur))
                } else {
                    // Wrap-free random shift: k_j < N / 2 and r_0 + t < N / 2 => k_j + r_0 + t < N identically!
                    let safe_span = half_n.saturating_sub(max_votes_per_bit + 2).max(1);
                    let r0 = rng.next_range(safe_span);
                    let mut shifted = cur.add(&g_tr.mul(r0, curve), curve);
                    group_ops += 1;
                    let mut diff = 0i32;
                    for t in 0..max_votes_per_bit {
                        let ans = oracle.query(&shifted);
                        let vote_bit = ans ^ (((r0 + t) & 1) == 1);
                        if vote_bit {
                            diff += 1;
                        } else {
                            diff -= 1;
                        }
                        if diff.abs() >= thresh {
                            break;
                        }
                        shifted = shifted.add(&g_tr, curve);
                        group_ops += 1;
                    }
                    u64::from(diff > 0)
                };
                acc |= bj << j;
                if j + 1 < bits {
                    if bj == 1 {
                        cur = cur.sub(&g_tr, curve);
                        group_ops += 1;
                    }
                    cur = cur.mul(inv2, curve);
                    group_ops += 1;
                }
            }
            if acc < curve.n && curve.mul(acc, curve.g) == q_tracked.pt() {
                return ReductionResult {
                    recovered: Some(acc),
                    verified: true,
                    queries: oracle.queries() - q0,
                    group_ops,
                    attempts: attempt + 1,
                };
            }
        }
    }

    ReductionResult {
        recovered: None,
        verified: false,
        queries: oracle.queries() - q0,
        group_ops,
        attempts: max_attempts,
    }
}

/// Live noisy-oracle `MSB(k)` (`2k >= N`) dyadic doubling & interval-bisection reduction.
/// Maintains `P_j = [2^j]Q` (`1` EC doubling per bit) and exact interval `a * N <= 2^j * k < (a + 1) * N`,
/// recovering exact `k` via SPRT majority voting and verifying `[k_rec]G == Q`.
pub fn msb_binary_search_reduction<O: BitOracle>(
    curve: &Curve,
    q_tracked: &TrackedPoint,
    eps: f64,
    oracle: &mut O,
    max_attempts: u32,
) -> ReductionResult {
    let bits = curve.order_bits();
    let q0 = oracle.queries();
    let mut group_ops = 0u64;
    let base_t = sprt_threshold(bits, eps);
    let max_votes_per_bit = if eps >= 0.499 { 1u64 } else { 256u64 };

    for attempt in 0..max_attempts {
        let thresh = base_t + (attempt as i32) * 2;
        let mut p_j = *q_tracked;
        let mut a: u128 = 0;

        for j in 0..bits {
            let cj = if eps >= 0.499 {
                u128::from(oracle.query(&p_j))
            } else {
                let mut diff = 0i32;
                for _ in 0..max_votes_per_bit {
                    if oracle.query(&p_j) {
                        diff += 1;
                    } else {
                        diff -= 1;
                    }
                    if diff.abs() >= thresh {
                        break;
                    }
                }
                u128::from(diff > 0)
            };
            a = (a << 1) | cj;
            if j + 1 < bits {
                p_j = p_j.double(curve);
                group_ops += 1;
            }
        }

        let pow2 = 1u128 << bits;
        let k_cand = ((a * u128::from(curve.n) + pow2 - 1) >> bits) as u64;
        if k_cand < curve.n && curve.mul(k_cand, curve.g) == q_tracked.pt() {
            return ReductionResult {
                recovered: Some(k_cand),
                verified: true,
                queries: oracle.queries() - q0,
                group_ops,
                attempts: attempt + 1,
            };
        }
    }

    ReductionResult {
        recovered: None,
        verified: false,
        queries: oracle.queries() - q0,
        group_ops,
        attempts: max_attempts,
    }
}

/// Deterministic-oracle `MSB(k)` binary-search reduction using exact `(C, S)` random-shift
/// circular matched filtering on `Q' = [2^j]Q + [r_t]G` (needed when querying a deterministic
/// predictor such as a coordinate feature or deterministic noisy oracle, so every vote
/// evaluates a distinct curve point with zero boundary blind spots).
pub fn msb_binary_search_shifted<O: BitOracle>(
    curve: &Curve,
    q_tracked: &TrackedPoint,
    samples_per_bit: u64,
    oracle: &mut O,
    rng: &mut SplitMix64,
) -> ReductionResult {
    let bits = curve.order_bits();
    let q0 = oracle.queries();
    let g_tr = TrackedPoint::generator(curve);
    let mut group_ops = 0u64;
    let q1 = curve.n / 4;
    let q2 = curve.n / 2;
    let q3 = (3 * curve.n) / 4;
    let nf = curve.n as f64;

    let mut p_j = *q_tracked;
    let mut k_est = 0.0f64;

    for j in 0..bits {
        // Exact triangle-wave circular matched filters (|C(x)| + |S(x)| = 1 everywhere on [0, N)):
        // psi(r) = +1 on [0, N/2), -1 on [N/2, N); phi(r) = +1 on [N/4, 3N/4), -1 elsewhere.
        let mut c_acc = 0i64;
        let mut s_acc = 0i64;
        for _ in 0..samples_per_bit {
            let r = rng.next_range(curve.n);
            let shifted = p_j.add(&g_tr.mul(r, curve), curve);
            group_ops += 1;
            let o_sgn = if oracle.query(&shifted) { 1i64 } else { -1i64 };
            let psi = if r < q2 { 1i64 } else { -1i64 };
            let phi = if r >= q1 && r < q3 { 1i64 } else { -1i64 };
            c_acc += o_sgn * psi;
            s_acc += o_sgn * phi;
        }
        let c = c_acc as f64;
        let s = s_acc as f64;
        let norm = (c.abs() + s.abs()).max(1.0);
        let phase = if s >= 0.0 {
            if c < 0.0 {
                0.25 * (s / norm)
            } else {
                0.25 + 0.25 * (c / norm)
            }
        } else if c >= 0.0 {
            0.50 + 0.25 * (-s / norm)
        } else {
            0.75 + 0.25 * (-c / norm)
        };

        if j == 0 {
            k_est = phase * nf;
        } else {
            let scale = (1u64 << j) as f64;
            let pred = ((scale * k_est) / nf).rem_euclid(1.0);
            let mut delta = phase - pred;
            if delta > 0.5 {
                delta -= 1.0;
            } else if delta < -0.5 {
                delta += 1.0;
            }
            k_est = (k_est + delta * (nf / scale)).rem_euclid(nf);
        }

        if j + 1 < bits {
            p_j = p_j.double(curve);
            group_ops += 1;
        }
    }

    let k_cand = (k_est.round() as i64).rem_euclid(curve.n as i64) as u64;
    if curve.mul(k_cand, curve.g) == q_tracked.pt() {
        return ReductionResult {
            recovered: Some(k_cand),
            verified: true,
            queries: oracle.queries() - q0,
            group_ops,
            attempts: 1,
        };
    }

    ReductionResult {
        recovered: None,
        verified: false,
        queries: oracle.queries() - q0,
        group_ops,
        attempts: 1,
    }
}

/// Exact in-place Fast Walsh-Hadamard Transform (`len` must be a power of 2).
pub fn fwht_i64(buf: &mut [i64]) {
    let n = buf.len();
    assert!(n.is_power_of_two());
    let mut h = 1usize;
    while h < n {
        let step = h << 1;
        let mut i = 0usize;
        while i < n {
            for j in i..(i + h) {
                let u = buf[j];
                let v = buf[j + h];
                buf[j] = u + v;
                buf[j + h] = u - v;
            }
            i += step;
        }
        h = step;
    }
}

#[derive(Clone, Debug)]
pub struct GlResult {
    pub recovered: Option<u64>,
    pub verified: bool,
    pub queries: u64,
    pub candidate_rank: usize,
    pub peak_snr: f64,
    pub attempts: u32,
}

/// Genuine zero-dep Goldreich-Levin (1989) `m`-basis (`2^m`-point) FWHT list decoder.
/// Recovers all `b` bits of `k` from a noisy `<k, r> mod 2` oracle and verifies `[k_cand]G == Q`.
pub fn goldreich_levin_fwht<O: GlOracle>(
    curve: &Curve,
    q_pt: Point,
    m: u32,
    top_candidates: usize,
    oracle: &mut O,
    rng: &mut SplitMix64,
    max_attempts: u32,
) -> GlResult {
    let bits = curve.order_bits();
    let mask = if bits >= 64 {
        u64::MAX
    } else {
        (1u64 << bits) - 1
    };
    let size = 1usize << m;
    let q0 = oracle.queries();
    let mut last_snr = 0.0f64;

    for attempt in 0..max_attempts {
        // Sample `m` random `b`-bit basis vectors and form all `2^m` XOR combinations.
        let mut basis = vec![0u64; m as usize];
        for b_vec in &mut basis {
            *b_vec = rng.next_u64() & mask;
        }
        let mut r_comb = vec![0u64; size];
        for u in 1..size {
            let lsb = u.trailing_zeros() as usize;
            r_comb[u] = r_comb[u ^ (1 << lsb)] ^ basis[lsb];
        }

        let mut energy = vec![0i128; size];
        let mut cand_keys = vec![0u64; size];
        let mut buf = vec![0i64; size];

        for i in 0..bits {
            let ei = 1u64 << i;
            for u in 0..size {
                let bit = oracle.query_inner_prod(r_comb[u] ^ ei);
                buf[u] = if bit { -1 } else { 1 };
            }
            fwht_i64(&mut buf);
            for v in 0..size {
                let w = buf[v];
                energy[v] += i128::from(w) * i128::from(w);
                if w < 0 {
                    cand_keys[v] |= ei;
                }
            }
        }

        let mut order: Vec<usize> = (0..size).collect();
        order.sort_unstable_by(|&a, &b| energy[b].cmp(&energy[a]));

        let top_e = energy[order[0]] as f64;
        let rms_w = (top_e / f64::from(bits)).sqrt();
        last_snr = rms_w / (size as f64).sqrt();

        let check_limit = top_candidates.min(size);
        for (rank_idx, &v) in order.iter().take(check_limit).enumerate() {
            let k_cand = cand_keys[v];
            if k_cand < curve.n && curve.mul(k_cand, curve.g) == q_pt {
                return GlResult {
                    recovered: Some(k_cand),
                    verified: true,
                    queries: oracle.queries() - q0,
                    candidate_rank: rank_idx + 1,
                    peak_snr: last_snr,
                    attempts: attempt + 1,
                };
            }
        }
    }

    GlResult {
        recovered: None,
        verified: false,
        queries: oracle.queries() - q0,
        candidate_rank: 0,
        peak_snr: last_snr,
        attempts: max_attempts,
    }
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u32,
}

/// Canonical `W`-branch `<-1>`-quotient Pollard rho with exact first-collision detection
/// and deterministic 2-cycle doubling escape.
pub fn solve_pollard_rho_w(
    curve: &Curve,
    q_pt: Point,
    walk_width: usize,
    rng: &mut SplitMix64,
) -> RhoResult {
    assert!(walk_width.is_power_of_two());
    let mask = walk_width - 1;
    let mut step_pts = Vec::with_capacity(walk_width);
    let mut step_a = Vec::with_capacity(walk_width);
    let mut step_b = Vec::with_capacity(walk_width);
    for _ in 0..walk_width {
        let a = 1 + rng.next_range(curve.n - 1);
        let b = 1 + rng.next_range(curve.n - 1);
        let pt = curve.add(curve.mul(a, curve.g), curve.mul(b, q_pt));
        step_pts.push(pt);
        step_a.push(a);
        step_b.push(b);
    }

    let mut total_steps = 0u64;
    for restart in 0..16u32 {
        let mut a = 1 + rng.next_range(curve.n - 1);
        let mut b = 1 + rng.next_range(curve.n - 1);
        let mut pt = curve.add(curve.mul(a, curve.g), curve.mul(b, q_pt));

        let mut seen: HashMap<u64, (u64, u64)> = HashMap::new();
        let mut prev_x: Option<u64> = None;

        let limit = ((12.0 * (curve.n as f64).sqrt()).ceil() as u64).max(1024);
        for _ in 0..limit {
            let (x, y) = match pt {
                Point::Infinity => {
                    a = 1 + rng.next_range(curve.n - 1);
                    b = 1 + rng.next_range(curve.n - 1);
                    pt = curve.add(curve.mul(a, curve.g), curve.mul(b, q_pt));
                    total_steps += 1;
                    continue;
                }
                Point::Affine(x, y) => (x, y),
            };
            // Canonical <-1> quotient representative: y_canon = min(y, p - y).
            if y > curve.p - y {
                pt = Point::Affine(x, curve.p - y);
                a = mod_sub(0, a, curve.n);
                b = mod_sub(0, b, curve.n);
            }

            if let Some(&(a0, b0)) = seen.get(&x) {
                // Either [a]G + [b]Q == [a0]G + [b0]Q or == -([a0]G + [b0]Q).
                let candidates = [
                    (mod_sub(a0, a, curve.n), mod_sub(b, b0, curve.n)),
                    (
                        mod_add(a0, a, curve.n),
                        mod_sub(0, mod_add(b, b0, curve.n), curve.n),
                    ),
                ];
                for &(num, den) in &candidates {
                    if den != 0 {
                        if let Some(inv_d) = mod_inv(den, curve.n) {
                            let k = mod_mul(num, inv_d, curve.n);
                            if curve.mul(k, curve.g) == q_pt {
                                return RhoResult {
                                    recovered: k,
                                    verified: true,
                                    steps: total_steps,
                                    restarts: restart,
                                };
                            }
                        }
                    }
                }
                // Fruitless <-1>-quotient cycle ((a, b) == +/-(a0, b0)): escape immediately via doubling.
                pt = curve.double(pt);
                a = mod_add(a, a, curve.n);
                b = mod_add(b, b, curve.n);
                total_steps += 1;
                prev_x = None;
                continue;
            } else {
                seen.insert(x, (a, b));
            }

            let idx = (x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 56) as usize & mask;
            let mut next_pt = curve.add(pt, step_pts[idx]);
            let mut next_a = mod_add(a, step_a[idx], curve.n);
            let mut next_b = mod_add(b, step_b[idx], curve.n);
            total_steps += 1;

            // Deterministic 2-cycle escape on E / <-1>.
            if let Point::Affine(nx, _) = next_pt {
                if Some(nx) == prev_x {
                    next_pt = curve.double(pt);
                    next_a = mod_add(a, a, curve.n);
                    next_b = mod_add(b, b, curve.n);
                    total_steps += 1;
                }
            }
            prev_x = Some(x);
            pt = next_pt;
            a = next_a;
            b = next_b;
        }
    }
    panic!("Pollard rho failed to converge within 16 restarts");
}

pub const PREDICTOR_NAMES: [&str; 12] = [
    "x_mod_2",
    "y_mod_2",
    "legendre_x",
    "legendre_x2_plus_A",
    "x_lt_half_p",
    "x_2Q_lt_half_p",
    "x_Q_plus_G_lt_half_p",
    "popcount_x_mod_2",
    "popcount_y_mod_2",
    "x_mod_3_eq_0",
    "s3_G_2G_Q_mod_2",
    "legendre_x_minus_xG",
];

/// Evaluate one of the 12 coordinate-only predictors purely from `Q`'s coordinates on `E(F_p)`.
/// ZERO access to discrete logarithm `k`.
pub fn eval_coord_predictor(pred_idx: usize, curve: &Curve, q: Point) -> bool {
    let (x, y) = match q {
        Point::Infinity => return false,
        Point::Affine(x, y) => (x, y),
    };
    let xg = match curve.g {
        Point::Affine(gx, _) => gx,
        Point::Infinity => 0,
    };
    let x2g = match curve.two_g {
        Point::Affine(gx2, _) => gx2,
        Point::Infinity => 0,
    };
    match pred_idx {
        0 => (x & 1) == 1,
        1 => (y & 1) == 1,
        2 => legendre_symbol(x, curve.p) == 1,
        3 => {
            let v = mod_add(mod_mul(x, x, curve.p), curve.a, curve.p);
            legendre_symbol(v, curve.p) == 1
        }
        4 => u128::from(x) * 2 < u128::from(curve.p),
        5 => match curve.double(q) {
            Point::Affine(x2, _) => u128::from(x2) * 2 < u128::from(curve.p),
            Point::Infinity => false,
        },
        6 => match curve.add(q, curve.g) {
            Point::Affine(xp, _) => u128::from(xp) * 2 < u128::from(curve.p),
            Point::Infinity => false,
        },
        7 => (x.count_ones() & 1) == 1,
        8 => (y.count_ones() & 1) == 1,
        9 => (x % 3) == 0,
        10 => (curve.semaev_s3(xg, x2g, x) & 1) == 1,
        11 => {
            let d = mod_sub(x, xg, curve.p);
            legendre_symbol(d, curve.p) == 1
        }
        _ => panic!("invalid predictor index {pred_idx}"),
    }
}

/// Evaluate all 12 coordinate-only predictors on `Q` in a single pass.
pub fn eval_all_coord_predictors(curve: &Curve, q: Point) -> [bool; 12] {
    let mut out = [false; 12];
    for (idx, slot) in out.iter_mut().enumerate() {
        *slot = eval_coord_predictor(idx, curve, q);
    }
    out
}

/// Coordinate-only plug-in `BitOracle` wrapper (strictly inspects `p.pt()`, NEVER `scalar`).
pub struct CoordBitOracle<'a> {
    curve: &'a Curve,
    pred_idx: usize,
    count: u64,
}

impl<'a> CoordBitOracle<'a> {
    pub fn new(curve: &'a Curve, pred_idx: usize) -> Self {
        Self {
            curve,
            pred_idx,
            count: 0,
        }
    }
}

impl BitOracle for CoordBitOracle<'_> {
    fn query(&mut self, p: &TrackedPoint) -> bool {
        self.count += 1;
        eval_coord_predictor(self.pred_idx, self.curve, p.pt())
    }

    fn queries(&self) -> u64 {
        self.count
    }
}

/// Coordinate-only plug-in `GlOracle`: evaluates `P_idx(Q + [r mod N]G)` strictly from coordinates.
pub struct CoordGlOracle<'a> {
    curve: &'a Curve,
    q_pt: Point,
    pred_idx: usize,
    count: u64,
}

impl<'a> CoordGlOracle<'a> {
    pub fn new(curve: &'a Curve, q_pt: Point, pred_idx: usize) -> Self {
        Self {
            curve,
            q_pt,
            pred_idx,
            count: 0,
        }
    }
}

impl GlOracle for CoordGlOracle<'_> {
    fn query_inner_prod(&mut self, r: u64) -> bool {
        self.count += 1;
        let pt = self.curve.add(self.q_pt, self.curve.mul(r % self.curve.n, self.curve.g));
        eval_coord_predictor(self.pred_idx, self.curve, pt)
    }

    fn queries(&self) -> u64 {
        self.count
    }
}

#[derive(Clone, Debug)]
pub struct BinaryCellStats {
    pub n00: u64,
    pub n01: u64,
    pub n10: u64,
    pub n11: u64,
    pub total: u64,
    pub acc: f64,
    pub abs_bias: f64,
    pub z_acc: f64,
    pub z_phi: f64,
    pub auc: f64,
    pub mi_raw_bits: f64,
    pub mi_bc_bits: f64,
}

/// Exact `2x2` contingency table statistics: accuracy, binomial Z, phi Z, tie-aware Mann-Whitney AUC,
/// and Miller-Madow bias-corrected mutual information in bits.
pub fn compute_binary_cell_stats(n00: u64, n01: u64, n10: u64, n11: u64) -> BinaryCellStats {
    let total = n00 + n01 + n10 + n11;
    let m = total as f64;
    let hits = (n00 + n11) as f64;
    let acc = hits / m;
    let abs_bias = (acc - 0.5).abs();
    let z_acc = 2.0 * m.sqrt() * (acc - 0.5);

    let r0 = (n00 + n01) as f64; // pred == 0
    let r1 = (n10 + n11) as f64; // pred == 1
    let c0 = (n00 + n10) as f64; // truth == 0
    let c1 = (n01 + n11) as f64; // truth == 1
    let denom = (r0 * r1 * c0 * c1).sqrt();
    let z_phi = if denom > 0.0 {
        ((n11 as f64 * n00 as f64 - n10 as f64 * n01 as f64) / denom) * m.sqrt()
    } else {
        0.0
    };

    // Exact tie-aware Mann-Whitney AUC for binary score P in {0,1} vs binary label Y in {0,1}:
    // AUC = P(P1 > P0) + 0.5 * P(P1 == P0) = 0.5 + 0.5 * (P(P=1|Y=1) - P(P=1|Y=0)).
    let auc = if c0 > 0.0 && c1 > 0.0 {
        0.5 + 0.5 * ((n11 as f64) / c1 - (n10 as f64) / c0)
    } else {
        0.5
    };

    let mut mi_raw = 0.0f64;
    for &(cnt, row, col) in &[
        (n00 as f64, r0, c0),
        (n01 as f64, r0, c1),
        (n10 as f64, r1, c0),
        (n11 as f64, r1, c1),
    ] {
        if cnt > 0.0 && row > 0.0 && col > 0.0 {
            let p_xy = cnt / m;
            let ratio = (cnt * m) / (row * col);
            mi_raw += p_xy * ratio.log2();
        }
    }
    let mm_bias = 1.0 / (2.0 * m * std::f64::consts::LN_2);
    let mi_bc = (mi_raw - mm_bias).max(0.0);

    BinaryCellStats {
        n00,
        n01,
        n10,
        n11,
        total,
        acc,
        abs_bias,
        z_acc,
        z_phi,
        auc,
        mi_raw_bits: mi_raw,
        mi_bc_bits: mi_bc,
    }
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub r2: f64,
    pub n: usize,
}

/// Ordinary least squares linear regression of `y` on `x` with 95% confidence interval (`t ~ 1.96` / exact `df` adjustment).
pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 3);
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
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (intercept + slope * x);
        sse += r * r;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = (n - 2) as f64;
    let se_slope = if sxx > 0.0 {
        ((sse / df) / sxx).sqrt()
    } else {
        0.0
    };
    // Exact 95% Student-t quantile for small df, 1.96 for large df.
    let t95 = match n - 2 {
        1 => 12.706,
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
        16..=25 => 2.074,
        26..=40 => 2.030,
        _ => 1.960,
    };
    OlsFit {
        slope,
        intercept,
        ci95_low: slope - t95 * se_slope,
        ci95_high: slope + t95 * se_slope,
        r2,
        n,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use sealed_oracle::{
        DeterministicNoisyMsbOracle, NoisyGlOracle, NoisyLsbOracle, NoisyMsbOracle,
    };

    #[test]
    fn test_odd_halving_and_lsb_exact_noisy() {
        let mut rng = SplitMix64::new(0x1111_2222_3333_4444);
        let curve = generate_prime_order_curve(16, &mut rng);
        let inv2 = (curve.n + 1) >> 1;
        assert_eq!(mod_mul(2, inv2, curve.n), 1);

        for &p_err in &[0.0, 0.15, 0.25, 0.30] {
            let eps = 0.5 - p_err;
            let k = 1 + rng.next_range(curve.n - 1);
            let q_tr = TrackedPoint::target(&curve, k);
            let mut oracle = NoisyLsbOracle::new(p_err, rng.next_u64());
            let res = lsb_halving_reduction(&curve, &q_tr, eps, &mut oracle, &mut rng, 4);
            assert!(res.verified, "LSB failed at p_err={p_err}");
            assert_eq!(res.recovered, Some(k));
        }
    }

    #[test]
    fn test_msb_exact_noisy_and_deterministic_shifted() {
        let mut rng = SplitMix64::new(0x5555_6666_7777_8888);
        let curve = generate_prime_order_curve(16, &mut rng);

        for &p_err in &[0.0, 0.15, 0.25, 0.30] {
            let eps = 0.5 - p_err;
            let k = 1 + rng.next_range(curve.n - 1);
            let q_tr = TrackedPoint::target(&curve, k);
            let mut oracle = NoisyMsbOracle::new(curve.n, p_err, rng.next_u64());
            let res = msb_binary_search_reduction(&curve, &q_tr, eps, &mut oracle, 4);
            assert!(res.verified, "MSB failed at p_err={p_err}");
            assert_eq!(res.recovered, Some(k));
        }

        // Verify deterministic shifted MSB solver works on a genuine deterministic 75% oracle.
        let mut det_hits = 0u32;
        for _ in 0..8 {
            let k = 1 + rng.next_range(curve.n - 1);
            let q_tr = TrackedPoint::target(&curve, k);
            let mut det_oracle = DeterministicNoisyMsbOracle::new(curve.n, 0.25, rng.next_u64());
            let res = msb_binary_search_shifted(&curve, &q_tr, 160, &mut det_oracle, &mut rng);
            if res.verified && res.recovered == Some(k) {
                det_hits += 1;
            }
        }
        assert!(det_hits >= 5, "deterministic shifted MSB only hit {det_hits}/8");
    }

    #[test]
    fn test_fwht_parseval_and_goldreich_levin() {
        // Exact Parseval & involution check on m = 8 (256 points).
        let mut rng = SplitMix64::new(0x9999_aaaa_bbbb_cccc);
        let orig: Vec<i64> = (0..256)
            .map(|_| if (rng.next_u64() & 1) == 1 { 1 } else { -1 })
            .collect();
        let mut buf = orig.clone();
        fwht_i64(&mut buf);
        let lhs: i128 = buf.iter().map(|&v| i128::from(v) * i128::from(v)).sum();
        let rhs: i128 = 256 * orig.iter().map(|&v| i128::from(v) * i128::from(v)).sum::<i128>();
        assert_eq!(lhs, rhs);
        fwht_i64(&mut buf);
        for (a, &b) in orig.iter().zip(buf.iter()) {
            assert_eq!(a * 256, b);
        }

        // Live Goldreich-Levin recovery at eps = 0.20 (70% accuracy).
        let curve = generate_prime_order_curve(16, &mut rng);
        for &eps in &[0.35, 0.25, 0.20] {
            let k = 1 + rng.next_range(curve.n - 1);
            let q_pt = curve.mul(k, curve.g);
            let mut oracle = NoisyGlOracle::new(k, 0.5 - eps, rng.next_u64());
            let res = goldreich_levin_fwht(&curve, q_pt, 8, 16, &mut oracle, &mut rng, 4);
            assert!(res.verified, "GL failed at eps={eps}");
            assert_eq!(res.recovered, Some(k));
            assert_eq!(res.candidate_rank, 1);
        }
    }

    #[test]
    fn test_pollard_rho_and_semaev_s3() {
        let mut rng = SplitMix64::new(0xdead_beef_cafe_babe);
        let curve = generate_prime_order_curve(16, &mut rng);
        let k = 1 + rng.next_range(curve.n - 1);
        let q = curve.mul(k, curve.g);
        let rho = solve_pollard_rho_w(&curve, q, 16, &mut rng);
        assert!(rho.verified);
        assert_eq!(rho.recovered, k);

        // Semaev S_3 vanishes identically on x(G), x(2G), x(3G).
        let p3 = curve.add(curve.g, curve.two_g);
        if let (Point::Affine(x1, _), Point::Affine(x2, _), Point::Affine(x3, _)) =
            (curve.g, curve.two_g, p3)
        {
            assert_eq!(curve.semaev_s3(x1, x2, x3), 0);
        }
    }

    #[test]
    fn test_binary_stats_and_ols() {
        let s = compute_binary_cell_stats(8000, 8000, 8000, 8000);
        assert!((s.acc - 0.5).abs() < 1e-12);
        assert!((s.auc - 0.5).abs() < 1e-12);
        assert!(s.mi_bc_bits == 0.0);

        let xs = [1.0, 2.0, 3.0, 4.0, 5.0];
        let ys = [2.0, 4.0, 6.0, 8.0, 10.0];
        let fit = ols_fit(&xs, &ys);
        assert!((fit.slope - 2.0).abs() < 1e-12);
        assert!((fit.r2 - 1.0).abs() < 1e-12);
    }
}
