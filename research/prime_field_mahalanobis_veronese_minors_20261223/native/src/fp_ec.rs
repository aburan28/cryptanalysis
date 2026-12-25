//! Deterministic `SplitMix64`, Barrett `F_p` counting arithmetic, Weierstrass curve ops,
//! certified prime-order curve generation, and BSGS `eval_point`.

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub const fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn from_domain(master: u64, domain: u64, stream_idx: u64, bits: u32, inst_idx: u64) -> Self {
        let mut s = master ^ domain.rotate_left(17);
        s ^= stream_idx.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        s ^= (bits as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        s ^= inst_idx.wrapping_mul(0x94D0_49BB_1331_11EB);
        let mut rng = Self::new(s);
        let _ = rng.next_u64();
        let _ = rng.next_u64();
        rng
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Unbiased Lemire-style draw in `[lo, hi]` (`lo <= hi`).
    #[inline]
    pub fn range_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        let span = hi - lo + 1;
        let zone = u64::MAX - (u64::MAX % span);
        loop {
            let r = self.next_u64();
            if r < zone {
                return lo + (r % span);
            }
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub muls: u64,
    pub sqrs: u64,
    pub invs: u64,
    pub adds_uncharged: u64,
    pub curve_ops: u64,
    pub det_checks: u64,
    pub kernels_built: u64,
    pub schur_steps: u64,
    pub signature_hashes: u64,
    pub canonicalisations_uncharged: u64,
}

impl OpCounter {
    #[inline]
    pub const fn fm_at(&self, inv_weight: u64) -> u64 {
        self.muls + self.sqrs + inv_weight * self.invs
    }

    #[inline]
    pub const fn fm(&self) -> u64 {
        self.fm_at(10)
    }
}

/// Fast exact 64-bit Barrett modular arithmetic over `F_p` for odd primes `3 < p < 2^31`.
#[derive(Clone, Copy, Debug)]
pub struct Fp {
    pub p: u64,
    mu: u64,
}

impl Fp {
    pub fn new(p: u64) -> Self {
        assert!(p > 3 && p < (1u64 << 31));
        let mu = ((1u128 << 64) / (p as u128)) as u64;
        Self { p, mu }
    }

    #[inline]
    pub fn reduce_prod(&self, prod: u64) -> u64 {
        let q = (((prod as u128) * (self.mu as u128)) >> 64) as u64;
        let mut r = prod - q.wrapping_mul(self.p);
        if r >= self.p {
            r -= self.p;
        }
        if r >= self.p {
            r -= self.p;
        }
        r
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64, ctr: &mut OpCounter) -> u64 {
        ctr.adds_uncharged += 1;
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64, ctr: &mut OpCounter) -> u64 {
        ctr.adds_uncharged += 1;
        if a >= b { a - b } else { self.p + a - b }
    }

    #[inline]
    pub fn neg(&self, a: u64, ctr: &mut OpCounter) -> u64 {
        ctr.adds_uncharged += 1;
        if a == 0 { 0 } else { self.p - a }
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64, ctr: &mut OpCounter) -> u64 {
        ctr.muls += 1;
        self.reduce_prod(a * b)
    }

    #[inline]
    pub fn sqr(&self, a: u64, ctr: &mut OpCounter) -> u64 {
        ctr.sqrs += 1;
        self.reduce_prod(a * a)
    }

    #[inline]
    pub fn inv(&self, a: u64, ctr: &mut OpCounter) -> Option<u64> {
        if a == 0 {
            return None;
        }
        ctr.invs += 1;
        mod_inv_u64(a % self.p, self.p)
    }

    #[inline]
    pub fn add_raw(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }

    #[inline]
    pub fn sub_raw(&self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { self.p + a - b }
    }

    #[inline]
    pub fn mul_raw(&self, a: u64, b: u64) -> u64 {
        self.reduce_prod(a * b)
    }
}

#[inline]
pub fn mod_inv_u64(a: u64, m: u64) -> Option<u64> {
    if a == 0 || m <= 1 {
        return None;
    }
    let mut t: i64 = 0;
    let mut new_t: i64 = 1;
    let mut r: i64 = m as i64;
    let mut new_r: i64 = (a % m) as i64;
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
        t += m as i64;
    }
    Some(t as u64)
}

pub fn mod_pow_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) != 0 {
            acc = ((acc as u128 * base as u128) % (m as u128)) as u64;
        }
        base = ((base as u128 * base as u128) % (m as u128)) as u64;
        exp >>= 1;
    }
    acc
}

/// Deterministic Miller-Rabin primality test exact for all `u64`.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for small in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n.is_multiple_of(small) {
            return false;
        }
    }
    let d_unshifted = n - 1;
    let s = d_unshifted.trailing_zeros();
    let d = d_unshifted >> s;
    for a in [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = mod_pow_u64(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = ((x as u128 * x as u128) % (n as u128)) as u64;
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

/// Tonelli-Shanks square root modulo an odd prime `p`.
pub fn mod_sqrt_u64(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if mod_pow_u64(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow_u64(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow_u64(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow_u64(z, q, p);
    let mut t = mod_pow_u64(a, q, p);
    let mut r = mod_pow_u64(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = ((t as u128 * t as u128) % (p as u128)) as u64;
        while tt != 1 {
            tt = ((tt as u128 * tt as u128) % (p as u128)) as u64;
            i += 1;
        }
        let b = mod_pow_u64(c, 1u64 << (m - i - 1), p);
        m = i;
        c = ((b as u128 * b as u128) % (p as u128)) as u64;
        t = ((t as u128 * c as u128) % (p as u128)) as u64;
        r = ((r as u128 * b as u128) % (p as u128)) as u64;
    }
    Some(r)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Inf,
    Aff { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub fp: Fp,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64) -> Option<Self> {
        let fp = Fp::new(p);
        let a = a % p;
        let b = b % p;
        if a == 0 || b == 0 {
            return None; // exclude j in {0, 1728}
        }
        let a3 = fp.mul_raw(fp.mul_raw(a, a), a);
        let b2 = fp.mul_raw(b, b);
        let disc = fp.add_raw(fp.mul_raw(4 % p, a3), fp.mul_raw(27 % p, b2));
        if disc == 0 {
            return None;
        }
        Some(Self { fp, a, b })
    }

    #[inline]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff { x, y } => {
                let lhs = self.fp.mul_raw(y, y);
                let x2 = self.fp.mul_raw(x, x);
                let x3 = self.fp.mul_raw(x2, x);
                let ax = self.fp.mul_raw(self.a, x);
                let rhs = self.fp.add_raw(self.fp.add_raw(x3, ax), self.b);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg_raw(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff { x, y } => {
                let ny = if y == 0 { 0 } else { self.fp.p - y };
                Point::Aff { x, y: ny }
            }
        }
    }

    #[inline]
    pub fn neg_charged(&self, pt: Point, ctr: &mut OpCounter) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff { x, y } => Point::Aff {
                x,
                y: self.fp.neg(y, ctr),
            },
        }
    }

    pub fn double_raw(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff { x, y } => {
                if y == 0 {
                    return Point::Inf;
                }
                let p = self.fp.p;
                let x2 = self.fp.mul_raw(x, x);
                let num = self.fp.add_raw(self.fp.mul_raw(3 % p, x2), self.a);
                let den = self.fp.add_raw(y, y);
                let Some(den_inv) = mod_inv_u64(den, p) else {
                    return Point::Inf;
                };
                let lam = self.fp.mul_raw(num, den_inv);
                let lam2 = self.fp.mul_raw(lam, lam);
                let x3 = self.fp.sub_raw(self.fp.sub_raw(lam2, x), x);
                let y3 = self.fp.sub_raw(self.fp.mul_raw(lam, self.fp.sub_raw(x, x3)), y);
                Point::Aff { x: x3, y: y3 }
            }
        }
    }

    pub fn add_raw(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Aff { x: x1, y: y1 }, Point::Aff { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double_raw(p1);
                    }
                    return Point::Inf;
                }
                let num = self.fp.sub_raw(y2, y1);
                let den = self.fp.sub_raw(x2, x1);
                let Some(den_inv) = mod_inv_u64(den, self.fp.p) else {
                    return Point::Inf;
                };
                let lam = self.fp.mul_raw(num, den_inv);
                let lam2 = self.fp.mul_raw(lam, lam);
                let x3 = self.fp.sub_raw(self.fp.sub_raw(lam2, x1), x2);
                let y3 = self.fp.sub_raw(self.fp.mul_raw(lam, self.fp.sub_raw(x1, x3)), y1);
                Point::Aff { x: x3, y: y3 }
            }
        }
    }

    pub fn scalar_mul_raw(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add_raw(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.double_raw(base);
            }
        }
        acc
    }

    pub fn double_charged(&self, pt: Point, ctr: &mut OpCounter) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff { x, y } => {
                if y == 0 {
                    return Point::Inf;
                }
                ctr.curve_ops += 1;
                let x2 = self.fp.sqr(x, ctr);
                let three_x2 = self.fp.add(self.fp.add(x2, x2, ctr), x2, ctr);
                let num = self.fp.add(three_x2, self.a, ctr);
                let den = self.fp.add(y, y, ctr);
                let Some(den_inv) = self.fp.inv(den, ctr) else {
                    return Point::Inf;
                };
                let lam = self.fp.mul(num, den_inv, ctr);
                let lam2 = self.fp.sqr(lam, ctr);
                let x3 = self.fp.sub(self.fp.sub(lam2, x, ctr), x, ctr);
                let dx = self.fp.sub(x, x3, ctr);
                let y3 = self.fp.sub(self.fp.mul(lam, dx, ctr), y, ctr);
                Point::Aff { x: x3, y: y3 }
            }
        }
    }

    pub fn add_charged(&self, p1: Point, p2: Point, ctr: &mut OpCounter) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Aff { x: x1, y: y1 }, Point::Aff { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double_charged(p1, ctr);
                    }
                    return Point::Inf;
                }
                ctr.curve_ops += 1;
                let num = self.fp.sub(y2, y1, ctr);
                let den = self.fp.sub(x2, x1, ctr);
                let Some(den_inv) = self.fp.inv(den, ctr) else {
                    return Point::Inf;
                };
                let lam = self.fp.mul(num, den_inv, ctr);
                let lam2 = self.fp.sqr(lam, ctr);
                let x3 = self.fp.sub(self.fp.sub(lam2, x1, ctr), x2, ctr);
                let dx = self.fp.sub(x1, x3, ctr);
                let y3 = self.fp.sub(self.fp.mul(lam, dx, ctr), y1, ctr);
                Point::Aff { x: x3, y: y3 }
            }
        }
    }

    pub fn scalar_mul_charged(&self, mut k: u64, mut base: Point, ctr: &mut OpCounter) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add_charged(acc, base, ctr);
            }
            k >>= 1;
            if k > 0 {
                base = self.double_charged(base, ctr);
            }
        }
        acc
    }
}

#[derive(Clone, Copy, Debug)]
pub struct CurveInstance {
    pub bits: u32,
    pub stream_name: &'static str,
    pub inst_idx: usize,
    pub curve: Curve,
    pub n_order: u64,
    pub p_gen: Point,
    pub q_target: Point,
    pub k_planted: u64,
}

fn sample_curve_point(curve: &Curve, rng: &mut SplitMix64) -> Point {
    let p = curve.fp.p;
    for _ in 0..512 {
        let x = rng.range_inclusive(0, p - 1);
        let x2 = curve.fp.mul_raw(x, x);
        let x3 = curve.fp.mul_raw(x2, x);
        let ax = curve.fp.mul_raw(curve.a, x);
        let rhs = curve.fp.add_raw(curve.fp.add_raw(x3, ax), curve.b);
        if let Some(mut y) = mod_sqrt_u64(rhs, p) {
            if (rng.next_u64() & 1) != 0 && y != 0 {
                y = p - y;
            }
            return Point::Aff { x, y };
        }
    }
    Point::Inf
}

/// Fast Hasse-interval BSGS returning `Some((N, G))` iff `#E(F_p) = N` is certified prime!
/// Note: for `p >= 17`, any prime `N in [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]` satisfies
/// `2*N > p + 1 + 2*sqrt(p)`, so a non-identity point `G` with `[N]G = O` certifies `#E(F_p) == N`.
pub fn certify_prime_order_curve(curve: &Curve, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    let p = curve.fp.p;
    let two_sqrt_p = (2.0 * (p as f64).sqrt()).ceil() as u64;
    let lo = (p + 1).saturating_sub(two_sqrt_p);
    let hi = p + 1 + two_sqrt_p;
    let width = hi - lo + 1;
    let m = (width as f64).sqrt().ceil() as u64 + 1;

    let g = sample_curve_point(curve, rng);
    if g == Point::Inf {
        return None;
    }

    // Baby steps: j * G for j = 0..m-1, sorted by (x, y) for O(log m) lookup.
    let mut babies: Vec<(u64, u64, u64)> = Vec::with_capacity(m as usize);
    let mut cur = Point::Inf;
    for j in 0..m {
        if let Point::Aff { x, y } = cur {
            babies.push((x, y, j));
        }
        cur = curve.add_raw(cur, g);
    }
    babies.sort_unstable_by_key(|&(x, y, _)| (x, y));
    let m_g = cur; // m * G

    // Giant steps: test `lo + i * m + j`: `[lo + i*m]G == -[j]G`.
    let mut giant = curve.scalar_mul_raw(lo, g);
    for i in 0..=m {
        let base_exp = lo + i * m;
        if base_exp > hi {
            break;
        }
        match giant {
            Point::Inf => {
                let cand = base_exp;
                if cand >= lo && cand <= hi && is_prime_u64(cand) {
                    return Some((cand, g));
                }
            }
            Point::Aff { x, y } => {
                let neg_y = if y == 0 { 0 } else { p - y };
                // Find all matching (x, neg_y) in babies
                let idx = babies.partition_point(|&(bx, by, _)| (bx, by) < (x, neg_y));
                let mut scan = idx;
                while scan < babies.len() && babies[scan].0 == x && babies[scan].1 == neg_y {
                    let j = babies[scan].2;
                    let cand = base_exp + j;
                    if cand >= lo
                        && cand <= hi
                        && is_prime_u64(cand)
                        && curve.scalar_mul_raw(cand, g) == Point::Inf
                    {
                        return Some((cand, g));
                    }
                    scan += 1;
                }
            }
        }
        giant = curve.add_raw(giant, m_g);
    }
    None
}

pub fn generate_prime_order_instance(
    bits: u32,
    stream_name: &'static str,
    inst_idx: usize,
    rng: &mut SplitMix64,
) -> CurveInstance {
    assert!((10..=30).contains(&bits));
    let lo_p = 1u64 << (bits - 1);
    let hi_p = (1u64 << bits) - 1;
    for _ in 0..100_000 {
        let cand_p = rng.range_inclusive(lo_p, hi_p) | 1;
        if !is_prime_u64(cand_p) {
            continue;
        }
        for _ in 0..8 {
            let a = rng.range_inclusive(1, cand_p - 1);
            let b = rng.range_inclusive(1, cand_p - 1);
            let Some(curve) = Curve::new(cand_p, a, b) else {
                continue;
            };
            let Some((n_order, p_gen)) = certify_prime_order_curve(&curve, rng) else {
                continue;
            };
            if n_order < lo_p / 2 || n_order > hi_p + (1u64 << ((bits / 2) + 2)) {
                continue;
            }
            // Enforce exact bit-length of N in [2^(bits-1), 2^bits - 1]
            if (64 - n_order.leading_zeros()) != bits {
                continue;
            }
            // At 28b, enforce N > C(30, 15) = 155,117,520 so optimal n' = 6, l = 18 matches PROTOCOL.md §2
            if bits == 28 && n_order <= 155_117_520 {
                continue;
            }
            let k_planted = rng.range_inclusive(2, n_order - 2);
            let q_target = curve.scalar_mul_raw(k_planted, p_gen);
            debug_assert!(q_target != Point::Inf);
            return CurveInstance {
                bits,
                stream_name,
                inst_idx,
                curve,
                n_order,
                p_gen,
                q_target,
                k_planted,
            };
        }
    }
    panic!("failed to generate certified prime-order curve at {bits} bits");
}

/// Public BSGS discrete-logarithm evaluator `eval_point(E, G, Q)` for toy verification.
pub fn eval_point(curve: &Curve, g: Point, q: Point) -> Option<u64> {
    if q == Point::Inf {
        return Some(0);
    }
    if g == Point::Inf {
        return None;
    }
    let max_order = curve.fp.p + 1 + (2.0 * (curve.fp.p as f64).sqrt()).ceil() as u64;
    let m = (max_order as f64).sqrt().ceil() as u64 + 1;
    let mut babies: Vec<(u64, u64, u64)> = Vec::with_capacity(m as usize);
    let mut cur = Point::Inf;
    for j in 0..m {
        if cur == q {
            return Some(j);
        }
        if let Point::Aff { x, y } = cur {
            babies.push((x, y, j));
        }
        cur = curve.add_raw(cur, g);
    }
    babies.sort_unstable_by_key(|&(x, y, _)| (x, y));
    let neg_m_g = curve.neg_raw(cur);
    let mut gamma = q;
    for i in 1..=m {
        gamma = curve.add_raw(gamma, neg_m_g);
        match gamma {
            Point::Inf => return Some(i * m),
            Point::Aff { x, y } => {
                let idx = babies.partition_point(|&(bx, by, _)| (bx, by) < (x, y));
                if idx < babies.len() && babies[idx].0 == x && babies[idx].1 == y {
                    let cand = i * m + babies[idx].2;
                    if curve.scalar_mul_raw(cand, g) == q {
                        return Some(cand);
                    }
                }
            }
        }
    }
    None
}
