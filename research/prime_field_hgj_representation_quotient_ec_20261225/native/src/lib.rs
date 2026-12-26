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

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        if upper <= 1 {
            return 0;
        }
        let threshold = upper.wrapping_neg() % upper;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % upper;
            }
        }
    }

    pub fn shuffle_usize(&mut self, slice: &mut [usize]) {
        let n = slice.len();
        if n <= 1 {
            return;
        }
        for i in (1..n).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

/// Exact GCD for u64.
pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Modular addition mod m.
#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) + u128::from(b)) % u128::from(m)) as u64
}

/// Modular subtraction mod m.
#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        (a - b) % m
    } else {
        m - ((b - a) % m)
    }
}

/// Modular multiplication mod m.
#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

/// Modular exponentiation a^e mod m.
pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

/// Extended Euclidean modular inverse of a mod m (returns None if gcd != 1).
pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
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

/// Deterministic Miller-Rabin primality test valid for all u64.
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
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    'witness: for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue 'witness;
        }
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

/// Exact integer square root floor(sqrt(n)).
pub fn isqrt_u64(n: u64) -> u64 {
    if n <= 1 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64 + 1;
    loop {
        let nx = (x + n / x) / 2;
        if nx >= x {
            return x;
        }
        x = nx;
    }
}

/// Exact binomial coefficient C(n, k).
pub fn choose_u64(n: usize, k: usize) -> u64 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut num: u128 = 1;
    for i in 0..k {
        num = num * ((n - i) as u128) / ((i + 1) as u128);
    }
    num as u64
}

/// Legendre symbol (a / p) for odd prime p: returns 0, 1, or -1.
pub fn legendre_u64(a: u64, p: u64) -> i8 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let v = pow_mod(r, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root mod odd prime p.
pub fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_u64(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_u64(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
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

/// Affine point on short Weierstrass curve y^2 = x^3 + a*x + b over F_p.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct EcPoint {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl EcPoint {
    pub const INF: Self = Self {
        x: 0,
        y: 0,
        inf: true,
    };

    pub fn new(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

/// Prime-order short Weierstrass elliptic curve over F_p.
#[derive(Clone, Debug)]
pub struct PrimeCurve {
    pub bits: usize,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: EcPoint,
}

impl PrimeCurve {
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = mul_mod(pt.y, pt.y, self.p);
        let x2 = mul_mod(pt.x, pt.x, self.p);
        let x3 = mul_mod(x2, pt.x, self.p);
        let ax = mul_mod(self.a, pt.x, self.p);
        let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
        lhs == rhs
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            EcPoint::new(pt.x, self.p - pt.y)
        }
    }

    pub fn double(&self, pt: EcPoint) -> EcPoint {
        if pt.inf || pt.y == 0 {
            return EcPoint::INF;
        }
        let x2 = mul_mod(pt.x, pt.x, self.p);
        let num = add_mod(mul_mod(3, x2, self.p), self.a, self.p);
        let den = mul_mod(2, pt.y, self.p);
        let Some(inv) = inv_mod(den, self.p) else {
            return EcPoint::INF;
        };
        let lam = mul_mod(num, inv, self.p);
        let x3 = sub_mod(
            sub_mod(mul_mod(lam, lam, self.p), pt.x, self.p),
            pt.x,
            self.p,
        );
        let y3 = sub_mod(mul_mod(lam, sub_mod(pt.x, x3, self.p), self.p), pt.y, self.p);
        EcPoint::new(x3, y3)
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if p1.y == p2.y {
                return self.double(p1);
            }
            return EcPoint::INF;
        }
        let num = sub_mod(p2.y, p1.y, self.p);
        let den = sub_mod(p2.x, p1.x, self.p);
        let Some(inv) = inv_mod(den, self.p) else {
            return EcPoint::INF;
        };
        let lam = mul_mod(num, inv, self.p);
        let x3 = sub_mod(
            sub_mod(mul_mod(lam, lam, self.p), p1.x, self.p),
            p2.x,
            self.p,
        );
        let y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, self.p), self.p), p1.y, self.p);
        EcPoint::new(x3, y3)
    }

    pub fn mul(&self, mut k: u64, mut base: EcPoint) -> EcPoint {
        let mut acc = EcPoint::INF;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }
}

/// Fast exact #E(F_p) via Legendre sum for p <= 2^18 (or Hasse BSGS).
/// For p <= 262144, Hasse-interval BSGS on a single random point is ~100x faster than O(p) Legendre sum!
pub fn count_curve_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, EcPoint)> {
    let dummy = PrimeCurve {
        bits: 0,
        p,
        a,
        b,
        n: 0,
        g: EcPoint::INF,
    };
    // Find a random non-2-torsion point on E(F_p)
    let mut pt = EcPoint::INF;
    for _ in 0..64 {
        let x = rng.gen_range(p);
        let rhs = add_mod(
            add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
            b,
            p,
        );
        if let Some(y) = sqrt_mod_p(rhs, p) {
            if y != 0 {
                pt = EcPoint::new(x, y);
                break;
            }
        }
    }
    if pt.inf {
        return None;
    }

    // Hasse bound: |#E - (p + 1)| <= 2 * sqrt(p)
    let two_sqrt = 2 * isqrt_u64(p) + 2;
    let lo = (p + 1).saturating_sub(two_sqrt);
    let hi = p + 1 + two_sqrt;
    let width = hi - lo + 1;
    let m = isqrt_u64(width) + 1;

    // Baby steps: j*pt for j in 0..m
    let mut baby: HashMap<EcPoint, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = EcPoint::INF;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = dummy.add(cur, pt);
    }

    // Giant steps: start at lo*pt, step by m*pt; find candidates k in [lo, hi] with k*pt = INF
    // Notice k*pt = INF <=> (lo + i*m + j)*pt = INF <=> -(lo + i*m)*pt == j*pt
    let step = dummy.mul(m, pt);
    let mut cur_giant = dummy.mul(lo, pt);
    let mut candidates = Vec::new();
    for i in 0..=m {
        let neg_g = dummy.neg(cur_giant);
        if let Some(&j) = baby.get(&neg_g) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi && dummy.mul(cand, pt).inf {
                candidates.push(cand);
            }
        }
        cur_giant = dummy.add(cur_giant, step);
    }
    if candidates.len() != 1 {
        // Order of pt wasn't uniquely determined in Hasse interval; skip non-prime-order candidate
        return None;
    }
    let ord = candidates[0];
    if !is_prime_u64(ord) {
        return None;
    }
    // Verify a second independent point also has order dividing `ord` (rules out cofactor > 1)
    for _ in 0..8 {
        let x = rng.gen_range(p);
        let rhs = add_mod(
            add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
            b,
            p,
        );
        if let Some(y) = sqrt_mod_p(rhs, p) {
            let q = EcPoint::new(x, y);
            if !dummy.mul(ord, q).inf {
                return None;
            }
        }
    }
    Some((ord, pt))
}

/// Generate a deterministic cold prime-order curve with bitlen(N) == bits and N != p (ordinary non-anomalous).
pub fn generate_prime_order_curve(bits: usize, rng: &mut SplitMix64) -> PrimeCurve {
    let lo_p = 1u64 << (bits - 1);
    let hi_p = 1u64 << bits;
    loop {
        let cand_p = lo_p + (rng.gen_range(hi_p - lo_p) | 1);
        if cand_p < 17 || !is_prime_u64(cand_p) {
            continue;
        }
        for _ in 0..16 {
            let a = 1 + rng.gen_range(cand_p - 1);
            let b = 1 + rng.gen_range(cand_p - 1);
            let disc = add_mod(
                mul_mod(4, mul_mod(mul_mod(a, a, cand_p), a, cand_p), cand_p),
                mul_mod(27, mul_mod(b, b, cand_p), cand_p),
                cand_p,
            );
            if disc == 0 {
                continue;
            }
            if let Some((n, g)) = count_curve_order_bsgs(cand_p, a, b, rng) {
                if n != cand_p && n >= lo_p && n < hi_p {
                    return PrimeCurve {
                        bits,
                        p: cand_p,
                        a,
                        b,
                        n,
                        g,
                    };
                }
            }
        }
    }
}

/// Helper: enumerate all k-combinations of 0..n as bitmasks (for small n <= 32).
pub fn gen_combinations(n: usize, k: usize) -> Vec<u32> {
    let mut out = Vec::with_capacity(choose_u64(n, k) as usize);
    fn rec(start: usize, n: usize, k: usize, cur: u32, out: &mut Vec<u32>) {
        if k == 0 {
            out.push(cur);
            return;
        }
        if start + k > n {
            return;
        }
        for i in start..=(n - k) {
            rec(i + 1, n, k - 1, cur | (1u32 << i), out);
        }
    }
    rec(0, n, k, 0, &mut out);
    out
}

/// Result of a Subset-Sum solver.
#[derive(Clone, Debug)]
pub struct SubsetSumSolve {
    pub found: bool,
    pub mask: u32,
    pub ops: u64,
    pub peak_ram: u64,
    pub trials: u64,
    pub m_bits: usize,
    pub r_count: u64,
}

pub fn verify_subsetsum(a: &[u64], target: u64, n: usize, e: u32) -> bool {
    if e.count_ones() as usize != n / 2 {
        return false;
    }
    let mask = (1u64 << n) - 1;
    let mut sum = 0u64;
    for (i, &ai) in a.iter().enumerate().take(n) {
        if ((e >> i) & 1) == 1 {
            sum = sum.wrapping_add(ai) & mask;
        }
    }
    sum == (target & mask)
}

/// Panel 1A: Standard 2-List MITM (`O(2^{n/2})` time & RAM).
pub fn solve_subsetsum_mitm(a: &[u64], target: u64, n: usize) -> SubsetSumSolve {
    let mask = (1u64 << n) - 1;
    let half = n / 2;
    let left_cnt = 1u32 << half;
    let mut ops = 0u64;
    let mut left: HashMap<u64, Vec<u32>> = HashMap::with_capacity(left_cnt as usize);
    for m in 0..left_cnt {
        let mut s = 0u64;
        for (i, &ai) in a.iter().enumerate().take(half) {
            if ((m >> i) & 1) == 1 {
                s = s.wrapping_add(ai) & mask;
            }
        }
        ops += 1;
        left.entry(s).or_default().push(m);
    }
    let peak_ram = u64::from(left_cnt);
    for m in 0..left_cnt {
        let mut s = 0u64;
        for i in 0..half {
            if ((m >> i) & 1) == 1 {
                s = s.wrapping_add(a[half + i]) & mask;
            }
        }
        ops += 1;
        let need = target.wrapping_sub(s) & mask;
        if let Some(bucket) = left.get(&need) {
            for &ml in bucket {
                ops += 1;
                let e = ml | (m << half);
                if e.count_ones() as usize == n / 2 {
                    return SubsetSumSolve {
                        found: true,
                        mask: e,
                        ops,
                        peak_ram,
                        trials: 1,
                        m_bits: 0,
                        r_count: 1,
                    };
                }
            }
        }
    }
    SubsetSumSolve {
        found: false,
        mask: 0,
        ops,
        peak_ram,
        trials: 1,
        m_bits: 0,
        r_count: 1,
    }
}

/// Panel 1B: Schroeppel-Shamir 4-List MITM (`O(2^{n/2})` time, `O(2^{n/4})` RAM).
pub fn solve_subsetsum_ss(a: &[u64], target: u64, n: usize) -> SubsetSumSolve {
    let mask = (1u64 << n) - 1;
    let q = n / 4;
    let m_mod = 1u64 << q;
    let mmask = m_mod - 1;
    let q_cnt = 1u32 << q;
    let mut ops = 0u64;

    let mut quarters: [Vec<(u64, u32)>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    for (qi, qvec) in quarters.iter_mut().enumerate() {
        qvec.reserve(q_cnt as usize);
        let base = qi * q;
        for m in 0..q_cnt {
            let mut s = 0u64;
            for i in 0..q {
                if ((m >> i) & 1) == 1 {
                    s = s.wrapping_add(a[base + i]) & mask;
                }
            }
            ops += 1;
            qvec.push((s, m));
        }
    }

    let mut b0: Vec<Vec<(u64, u32)>> = vec![Vec::new(); m_mod as usize];
    for &(s, m) in &quarters[0] {
        b0[(s & mmask) as usize].push((s, m));
    }
    let mut b2: Vec<Vec<(u64, u32)>> = vec![Vec::new(); m_mod as usize];
    for &(s, m) in &quarters[2] {
        b2[(s & mmask) as usize].push((s, m));
    }

    let base_ram = 4 * u64::from(q_cnt);
    let mut peak_ram = base_ram;

    for r in 0..m_mod {
        let mut ll: HashMap<u64, Vec<u32>> = HashMap::new();
        let mut ll_cnt = 0u64;
        for &(s1, m1) in &quarters[1] {
            let need0 = r.wrapping_sub(s1) & mmask;
            for &(s0, m0) in &b0[need0 as usize] {
                ops += 1;
                let sl = s0.wrapping_add(s1) & mask;
                ll.entry(sl).or_default().push(m0 | (m1 << q));
                ll_cnt += 1;
            }
        }
        if base_ram + ll_cnt > peak_ram {
            peak_ram = base_ram + ll_cnt;
        }
        let r2 = target.wrapping_sub(r) & mmask;
        for &(s3, m3) in &quarters[3] {
            let need2 = r2.wrapping_sub(s3) & mmask;
            for &(s2, m2) in &b2[need2 as usize] {
                ops += 1;
                let sr = s2.wrapping_add(s3) & mask;
                let need_l = target.wrapping_sub(sr) & mask;
                if let Some(bucket) = ll.get(&need_l) {
                    let mr = m2 | (m3 << q);
                    for &ml in bucket {
                        let e = ml | (mr << (2 * q));
                        if e.count_ones() as usize == n / 2 {
                            return SubsetSumSolve {
                                found: true,
                                mask: e,
                                ops,
                                peak_ram,
                                trials: r + 1,
                                m_bits: q,
                                r_count: 1,
                            };
                        }
                    }
                }
            }
        }
    }

    SubsetSumSolve {
        found: false,
        mask: 0,
        ops,
        peak_ram,
        trials: m_mod,
        m_bits: q,
        r_count: 1,
    }
}

/// Panel 1C: Live Howgrave-Graham-Joux (`HGJ`) Representation Technique.
pub fn solve_subsetsum_hgj(
    a: &[u64],
    target: u64,
    n: usize,
    rng: &mut SplitMix64,
    max_trials: u64,
) -> SubsetSumSolve {
    let mask = (1u64 << n) - 1;
    let half = n / 2;
    let wa = n / 8;
    let wb = n / 4 - wa;
    let r_bal = choose_u64(n / 4, wa) * choose_u64(n / 4, wb);
    let m_bits = (63 - r_bal.leading_zeros()).max(1) as usize;
    let m_mod = 1u64 << m_bits;
    let mmask = m_mod - 1;

    let combs_wa = gen_combinations(half, wa);
    let combs_wb = if wa == wb {
        Vec::new()
    } else {
        gen_combinations(half, wb)
    };

    let mut ops = 0u64;
    let mut peak_ram = 0u64;
    let mut idxs: Vec<usize> = (0..n).collect();

    let eval_list = |half_idx: &[usize], combs: &[u32], ops: &mut u64| -> Vec<(u64, u32)> {
        let mut out = Vec::with_capacity(combs.len());
        for &c in combs {
            let mut s = 0u64;
            let mut bm = 0u32;
            let mut tmp = c;
            while tmp != 0 {
                let bit = tmp.trailing_zeros() as usize;
                let orig = half_idx[bit];
                s = s.wrapping_add(a[orig]) & mask;
                bm |= 1u32 << orig;
                tmp &= tmp - 1;
            }
            *ops += 1;
            out.push((s, bm));
        }
        out
    };

    for trial in 1..=max_trials {
        rng.shuffle_usize(&mut idxs);
        let left_idx = &idxs[..half];
        let right_idx = &idxs[half..];

        let l1 = eval_list(left_idx, &combs_wa, &mut ops);
        let l2 = if wa == wb {
            eval_list(right_idx, &combs_wa, &mut ops)
        } else {
            eval_list(right_idx, &combs_wb, &mut ops)
        };

        let mut b1: Vec<Vec<(u64, u32)>> = vec![Vec::new(); m_mod as usize];
        for &(s, bm) in &l1 {
            b1[(s & mmask) as usize].push((s, bm));
        }

        let r = rng.gen_range(m_mod);
        let r2 = target.wrapping_sub(r) & mmask;

        // Level-1 hash-join: (s1 + s2) mod 2^m == r
        let mut ll: HashMap<u64, Vec<u32>> = HashMap::new();
        let mut ll_cnt = 0u64;
        for &(s2, bm2) in &l2 {
            let need1 = r.wrapping_sub(s2) & mmask;
            for &(s1, bm1) in &b1[need1 as usize] {
                ops += 1;
                let sl = s1.wrapping_add(s2) & mask;
                ll.entry(sl).or_default().push(bm1 | bm2);
                ll_cnt += 1;
            }
        }

        let cur_ram = (l1.len() + l2.len()) as u64 + ll_cnt;
        if cur_ram > peak_ram {
            peak_ram = cur_ram;
        }

        // Level-2 streaming join on (wa, wb) + (wa, wb) (exact match when wa == wb, and a = 2*wa when wa != wb)
        for &(s4, bm4) in &l2 {
            let need3 = r2.wrapping_sub(s4) & mmask;
            for &(s3, bm3) in &b1[need3 as usize] {
                ops += 1;
                let sr = s3.wrapping_add(s4) & mask;
                let need_l = target.wrapping_sub(sr) & mask;
                if let Some(bucket) = ll.get(&need_l) {
                    let bmr = bm3 | bm4;
                    for &bml in bucket {
                        if (bml & bmr) == 0 {
                            let e = bml | bmr;
                            if e.count_ones() as usize == n / 2 {
                                return SubsetSumSolve {
                                    found: true,
                                    mask: e,
                                    ops,
                                    peak_ram,
                                    trials: trial,
                                    m_bits,
                                    r_count: r_bal,
                                };
                            }
                        }
                    }
                }
            }
        }

        if wa != wb {
            // Build L3 (wb on left) and L4 (wa on right) to cover a = n/4 and a = 2*wb
            let l3 = eval_list(left_idx, &combs_wb, &mut ops);
            let l4 = eval_list(right_idx, &combs_wa, &mut ops);
            let mut b3: Vec<Vec<(u64, u32)>> = vec![Vec::new(); m_mod as usize];
            for &(s, bm) in &l3 {
                b3[(s & mmask) as usize].push((s, bm));
            }
            let mut lr_ba: HashMap<u64, Vec<u32>> = HashMap::new();
            let mut lr_cnt = 0u64;
            for &(s4, bm4) in &l4 {
                let need3 = r2.wrapping_sub(s4) & mmask;
                for &(s3, bm3) in &b3[need3 as usize] {
                    ops += 1;
                    let sr = s3.wrapping_add(s4) & mask;
                    let bmr = bm3 | bm4;
                    let need_l = target.wrapping_sub(sr) & mask;
                    if let Some(bucket) = ll.get(&need_l) {
                        for &bml in bucket {
                            if (bml & bmr) == 0 {
                                let e = bml | bmr;
                                if e.count_ones() as usize == n / 2 {
                                    return SubsetSumSolve {
                                        found: true,
                                        mask: e,
                                        ops,
                                        peak_ram: peak_ram.max(
                                            (l1.len() + l2.len() + l3.len() + l4.len()) as u64
                                                + ll_cnt
                                                + lr_cnt,
                                        ),
                                        trials: trial,
                                        m_bits,
                                        r_count: r_bal,
                                    };
                                }
                            }
                        }
                    }
                    lr_ba.entry(sr).or_default().push(bmr);
                    lr_cnt += 1;
                }
            }
            let cur_ram2 =
                (l1.len() + l2.len() + l3.len() + l4.len()) as u64 + ll_cnt + lr_cnt;
            if cur_ram2 > peak_ram {
                peak_ram = cur_ram2;
            }
            // Also check (wb, wa) + (wb, wa) for a = 2*wb
            for &(s4, bm4) in &l4 {
                let need3 = r.wrapping_sub(s4) & mmask;
                for &(s3, bm3) in &b3[need3 as usize] {
                    ops += 1;
                    let sl = s3.wrapping_add(s4) & mask;
                    let need_r = target.wrapping_sub(sl) & mask;
                    if let Some(bucket) = lr_ba.get(&need_r) {
                        let bml = bm3 | bm4;
                        for &bmr in bucket {
                            if (bml & bmr) == 0 {
                                let e = bml | bmr;
                                if e.count_ones() as usize == n / 2 {
                                    return SubsetSumSolve {
                                        found: true,
                                        mask: e,
                                        ops,
                                        peak_ram,
                                        trials: trial,
                                        m_bits,
                                        r_count: r_bal,
                                    };
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    SubsetSumSolve {
        found: false,
        mask: 0,
        ops,
        peak_ram,
        trials: max_trials,
        m_bits,
        r_count: r_bal,
    }
}

/// Panel 4: Matched W = 16 negation-map Pollard rho with Brent cycle detection and 2-cycle escape.
/// Returns (recovered_k, ops, ram_bytes, restarts).
pub fn pollard_rho_w16_neg(
    curve: &PrimeCurve,
    q: EcPoint,
    seed: u64,
) -> (Option<u64>, u64, u64, u64) {
    const W: usize = 16;
    // Fixed O(1) RAM: 16 jump points (16 * 40 B) + 2 walk states (80 B) = 720 B
    const RAM_BYTES: u64 = (W as u64) * 40 + 80;
    let mut rng = SplitMix64::new(seed);
    let mut total_ops = 0u64;

    for restart in 0u64..16 {
        let mut jump_a = [0u64; W];
        let mut jump_b = [0u64; W];
        let mut jump_p = [EcPoint::INF; W];
        for j in 0..W {
            let aj = 1 + rng.gen_range(curve.n - 1);
            let bj = 1 + rng.gen_range(curve.n - 1);
            jump_a[j] = aj;
            jump_b[j] = bj;
            jump_p[j] = curve.add(curve.mul(aj, curve.g), curve.mul(bj, q));
        }

        let step = |pt: EcPoint,
                    a: u64,
                    b: u64,
                    prev_x: u64,
                    ops: &mut u64|
         -> (EcPoint, u64, u64) {
            let mut idx = ((pt.x.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 60) as usize & (W - 1);
            let mut np = curve.add(pt, jump_p[idx]);
            *ops += 1;
            let mut na = add_mod(a, jump_a[idx], curve.n);
            let mut nb = add_mod(b, jump_b[idx], curve.n);
            if !np.inf && np.y > curve.p - np.y {
                np = EcPoint::new(np.x, curve.p - np.y);
                na = if na == 0 { 0 } else { curve.n - na };
                nb = if nb == 0 { 0 } else { curve.n - nb };
            }
            // Escape negation-map 2-cycle immediately
            if !np.inf && np.x == prev_x {
                idx = (idx + 1) & (W - 1);
                np = curve.add(pt, jump_p[idx]);
                *ops += 1;
                na = add_mod(a, jump_a[idx], curve.n);
                nb = add_mod(b, jump_b[idx], curve.n);
                if !np.inf && np.y > curve.p - np.y {
                    np = EcPoint::new(np.x, curve.p - np.y);
                    na = if na == 0 { 0 } else { curve.n - na };
                    nb = if nb == 0 { 0 } else { curve.n - nb };
                }
            }
            (np, na, nb)
        };

        let a0 = 1 + rng.gen_range(curve.n - 1);
        let b0 = 1 + rng.gen_range(curve.n - 1);
        let mut p0 = curve.add(curve.mul(a0, curve.g), curve.mul(b0, q));
        let mut ta = a0;
        let mut tb = b0;
        if !p0.inf && p0.y > curve.p - p0.y {
            p0 = EcPoint::new(p0.x, curve.p - p0.y);
            ta = curve.n - ta;
            tb = curve.n - tb;
        }
        let mut tort = p0;
        let (mut hare, mut ha, mut hb) = step(p0, ta, tb, u64::MAX, &mut total_ops);
        let mut prev_hare_x = p0.x;

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = 64 * isqrt_u64(curve.n) + 256;

        for _ in 0..max_steps {
            if !hare.inf && !tort.inf && hare.x == tort.x {
                // Match: either hare == tort or hare == -tort
                let (ea, eb) = if hare.y == tort.y {
                    (sub_mod(ta, ha, curve.n), sub_mod(hb, tb, curve.n))
                } else {
                    (add_mod(ta, ha, curve.n), add_mod(tb, hb, curve.n))
                };
                if eb != 0 {
                    if let Some(inv_b) = inv_mod(eb, curve.n) {
                        let k_cand = mul_mod(ea, inv_b, curve.n);
                        if curve.mul(k_cand, curve.g) == q {
                            return (Some(k_cand), total_ops, RAM_BYTES, restart);
                        }
                        let k_neg = sub_mod(0, k_cand, curve.n);
                        if curve.mul(k_neg, curve.g) == q {
                            return (Some(k_neg), total_ops, RAM_BYTES, restart);
                        }
                    }
                }
                break;
            }
            if lam == power {
                tort = hare;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let cur_x = hare.x;
            let next = step(hare, ha, hb, prev_hare_x, &mut total_ops);
            prev_hare_x = cur_x;
            hare = next.0;
            ha = next.1;
            hb = next.2;
            lam += 1;
        }
    }
    (None, total_ops, RAM_BYTES, 16)
}

/// Ordinary least squares slope of y vs x.
pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let num: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| (x - mx) * (y - my))
        .sum();
    let den: f64 = xs.iter().map(|&x| (x - mx) * (x - mx)).sum();
    if den == 0.0 {
        0.0
    } else {
        num / den
    }
}

/// Exact contingency-table mutual information (raw, Miller-Madow bias-corrected, conditional entropy H(V|U)) in bits.
pub fn contingency_mi_bits(counts: &[u64], rows: usize, cols: usize) -> (f64, f64, f64) {
    let total: u64 = counts.iter().sum();
    if total == 0 {
        return (0.0, 0.0, 0.0);
    }
    let nf = total as f64;
    let mut row_sums = vec![0u64; rows];
    let mut col_sums = vec![0u64; cols];
    for r in 0..rows {
        for c in 0..cols {
            let v = counts[r * cols + c];
            row_sums[r] += v;
            col_sums[c] += v;
        }
    }
    let mut h_u = 0.0f64;
    for &rs in &row_sums {
        if rs > 0 {
            let p = (rs as f64) / nf;
            h_u -= p * p.log2();
        }
    }
    let mut h_v = 0.0f64;
    for &cs in &col_sums {
        if cs > 0 {
            let p = (cs as f64) / nf;
            h_v -= p * p.log2();
        }
    }
    let mut h_uv = 0.0f64;
    for &v in counts {
        if v > 0 {
            let p = (v as f64) / nf;
            h_uv -= p * p.log2();
        }
    }
    let mi_raw = (h_u + h_v - h_uv).max(0.0);
    let h_v_given_u = (h_uv - h_u).max(0.0);
    let df = ((rows - 1) * (cols - 1)) as f64;
    let mm_bias = df / (2.0 * nf * std::f64::consts::LN_2);
    let mi_bc = (mi_raw - mm_bias).max(0.0);
    (mi_raw, mi_bc, h_v_given_u)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_arith_and_primality() {
        assert!(is_prime_u64(101));
        assert!(is_prime_u64(65537));
        assert!(!is_prime_u64(561));
        assert!(!is_prime_u64(4096));
        assert_eq!(gcd_u64(101, 64), 1);
        assert_eq!(choose_u64(6, 3), 20);
        assert_eq!(choose_u64(8, 4), 70);
        assert_eq!(choose_u64(12, 6), 924);
        assert_eq!(inv_mod(7, 101), Some(29));
    }

    #[test]
    fn test_curve_group_law_and_rep_split() {
        let mut rng = SplitMix64::new(42);
        let c = generate_prime_order_curve(12, &mut rng);
        assert!(is_prime_u64(c.n));
        assert!(c.is_on_curve(c.g));
        assert!(c.mul(c.n, c.g).inf);
        // Check overlapping scalar decomposition on a weight-6 scalar
        let k: u64 = 0b101_010_101_011; // weight 7 -> clear lowest bit -> weight 6
        let k = (k & !1) % c.n;
        let k = if k.count_ones() % 2 == 1 { k & (k - 1) } else { k };
        let q = c.mul(k, c.g);
        let ones: Vec<u32> = (0..64).filter(|&b| ((k >> b) & 1) == 1).collect();
        let half = ones.len() / 2;
        let mut kl = 0u64;
        for &b in &ones[..half] {
            kl |= 1u64 << b;
        }
        let kr = k ^ kl;
        assert_eq!(kl & kr, 0);
        assert_eq!(kl + kr, k);
        let sum = c.add(c.mul(kl, c.g), c.mul(kr, c.g));
        assert_eq!(sum, q);
    }

    #[test]
    fn test_subsetsum_all_three_solvers() {
        let mut rng = SplitMix64::new(123456);
        for &n in &[12usize, 16] {
            let mask = (1u64 << n) - 1;
            let a: Vec<u64> = (0..n).map(|_| rng.next_u64() & mask).collect();
            let mut idxs: Vec<usize> = (0..n).collect();
            rng.shuffle_usize(&mut idxs);
            let mut s = 0u64;
            for &i in &idxs[..(n / 2)] {
                s = s.wrapping_add(a[i]) & mask;
            }
            let r_mitm = solve_subsetsum_mitm(&a, s, n);
            let r_ss = solve_subsetsum_ss(&a, s, n);
            let r_hgj = solve_subsetsum_hgj(&a, s, n, &mut rng, 200);
            assert!(r_mitm.found && verify_subsetsum(&a, s, n, r_mitm.mask));
            assert!(r_ss.found && verify_subsetsum(&a, s, n, r_ss.mask));
            assert!(r_hgj.found && verify_subsetsum(&a, s, n, r_hgj.mask));
        }
    }

    #[test]
    fn test_pollard_rho_recovery() {
        let mut rng = SplitMix64::new(777);
        let c = generate_prime_order_curve(13, &mut rng);
        let k = 1 + rng.gen_range(c.n - 1);
        let q = c.mul(k, c.g);
        let (rec, ops, ram, _) = pollard_rho_w16_neg(&c, q, 999);
        assert_eq!(rec, Some(k));
        assert!(ops > 0);
        assert_eq!(ram, 720);
    }
}
