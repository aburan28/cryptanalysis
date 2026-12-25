use std::collections::HashMap;

/// Exact 64-bit SplitMix64 deterministic PRNG.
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

    pub fn next_u32_range(&mut self, bound: u32) -> u32 {
        debug_assert!(bound > 0);
        (self.next_u64() % u64::from(bound)) as u32
    }

    pub fn shuffle_usize(&mut self, slice: &mut [usize]) {
        let n = slice.len();
        for i in (1..n).rev() {
            let j = (self.next_u64() % (i as u64 + 1)) as usize;
            slice.swap(i, j);
        }
    }
}

/// Exact field-operation counter (mul, sqr, inv -> ops30 and ops10).
#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub mul: u64,
    pub sqr: u64,
    pub inv: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.mul + self.sqr + 30 * self.inv
    }

    pub fn ops10(&self) -> u64 {
        self.mul + self.sqr + 10 * self.inv
    }

    pub fn add_assign(&mut self, other: &OpCounter) {
        self.mul += other.mul;
        self.sqr += other.sqr;
        self.inv += other.inv;
    }
}

/// Fast 32-bit Montgomery prime field F_p for any odd prime 3 < p < 2^31.
#[derive(Clone, Copy, Debug)]
pub struct MontField {
    pub p: u32,
    pub p_inv: u32, // -p^{-1} mod 2^32
    pub r: u32,     // 2^32 mod p
    pub r2: u32,    // 2^64 mod p
}

impl MontField {
    pub fn new(p: u32) -> Self {
        assert!(p > 3 && (p & 1) == 1 && p < (1u32 << 31));
        // Newton iteration for p^{-1} mod 2^32
        let mut inv = 1u32;
        for _ in 0..5 {
            inv = inv.wrapping_mul(2u32.wrapping_sub(p.wrapping_mul(inv)));
        }
        let p_inv = inv.wrapping_neg();
        let p64 = u64::from(p);
        let r = ((1u64 << 32) % p64) as u32;
        let r2 = ((u128::from(r) * u128::from(r)) % u128::from(p64)) as u32;
        Self { p, p_inv, r, r2 }
    }

    #[inline(always)]
    pub fn redc(&self, t: u64) -> u32 {
        let m = (t as u32).wrapping_mul(self.p_inv);
        let u = (t + u64::from(m) * u64::from(self.p)) >> 32;
        let u32v = u as u32;
        if u32v >= self.p {
            u32v - self.p
        } else {
            u32v
        }
    }

    /// Branchless lazy Montgomery reduction: for `p < 2^29` and `a, b < 2*p`,
    /// returns `u < 2*p` congruent to `a * b * 2^{-32} (mod p)` with zero branches.
    #[inline(always)]
    pub fn mul_lazy(&self, a: u32, b: u32) -> u32 {
        let t = u64::from(a) * u64::from(b);
        let m = (t as u32).wrapping_mul(self.p_inv);
        ((t + u64::from(m) * u64::from(self.p)) >> 32) as u32
    }

    /// Normalize a lazy value `< 2*p` into `[0, p)`.
    #[inline(always)]
    pub fn norm_lazy(&self, a: u32) -> u32 {
        if a >= self.p {
            a - self.p
        } else {
            a
        }
    }

    #[inline(always)]
    pub fn to_mont(&self, a: u32) -> u32 {
        let a_red = if a >= self.p { a % self.p } else { a };
        self.redc(u64::from(a_red) * u64::from(self.r2))
    }

    #[inline(always)]
    pub fn from_mont(&self, a: u32) -> u32 {
        self.redc(u64::from(a))
    }

    #[inline(always)]
    pub fn add(&self, a: u32, b: u32) -> u32 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline(always)]
    pub fn sub(&self, a: u32, b: u32) -> u32 {
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline(always)]
    pub fn neg(&self, a: u32) -> u32 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline(always)]
    pub fn mul(&self, a: u32, b: u32) -> u32 {
        self.redc(u64::from(a) * u64::from(b))
    }

    #[inline(always)]
    pub fn sqr(&self, a: u32) -> u32 {
        self.redc(u64::from(a) * u64::from(a))
    }

    pub fn pow_mont(&self, mut base: u32, mut exp: u32) -> u32 {
        let mut acc = self.r;
        for _ in 0..32 {
            if exp == 0 {
                break;
            }
            if (exp & 1) == 1 {
                acc = self.mul(acc, base);
            }
            base = self.sqr(base);
            exp >>= 1;
        }
        acc
    }

    /// Standard modular inverse in normal representation via extended Euclidean algorithm.
    pub fn inv_std(&self, a: u32) -> u32 {
        let a = a % self.p;
        assert!(a != 0, "division by zero in F_p");
        let mut t: i64 = 0;
        let mut new_t: i64 = 1;
        let mut r: i64 = i64::from(self.p);
        let mut new_r: i64 = i64::from(a);
        for _ in 0..64 {
            if new_r == 0 {
                break;
            }
            let q = r / new_r;
            let tmp_t = t - q * new_t;
            t = new_t;
            new_t = tmp_t;
            let tmp_r = r - q * new_r;
            r = new_r;
            new_r = tmp_r;
        }
        assert_eq!(r, 1);
        if t < 0 {
            (t + i64::from(self.p)) as u32
        } else {
            t as u32
        }
    }

    /// Montgomery inverse (input and output in Montgomery form).
    pub fn inv_mont(&self, a_mont: u32) -> u32 {
        let std_val = self.from_mont(a_mont);
        self.to_mont(self.inv_std(std_val))
    }

    /// Montgomery batch inversion: inverts all nonzero entries of `inputs` (in Montgomery form).
    /// Zero entries map to 0. Charges exact mul/inv counts into `ops`.
    pub fn batch_inv_mont(&self, inputs: &[u32], out: &mut [u32], ops: &mut OpCounter) {
        let n = inputs.len();
        assert_eq!(out.len(), n);
        if n == 0 {
            return;
        }
        let mut prod = self.r;
        let mut nz_count = 0usize;
        for i in 0..n {
            out[i] = prod;
            if inputs[i] != 0 {
                if nz_count > 0 {
                    prod = self.mul(prod, inputs[i]);
                    ops.mul += 1;
                } else {
                    prod = inputs[i];
                }
                nz_count += 1;
            }
        }
        if nz_count == 0 {
            out.fill(0);
            return;
        }
        let mut inv_prod = self.inv_mont(prod);
        ops.inv += 1;
        for i in (0..n).rev() {
            if inputs[i] != 0 {
                let prefix = out[i];
                if nz_count > 1 {
                    out[i] = self.mul(inv_prod, prefix);
                    inv_prod = self.mul(inv_prod, inputs[i]);
                    ops.mul += 2;
                    nz_count -= 1;
                } else {
                    out[i] = inv_prod;
                    nz_count = 0;
                }
            } else {
                out[i] = 0;
            }
        }
    }
}

/// Fast binary Jacobi/Legendre symbol `(a / p)` in `{-1, 0, 1}` for odd prime `p`.
#[inline]
pub fn legendre_u32(a_in: u32, p_in: u32) -> i32 {
    let mut a = a_in % p_in;
    if a == 0 {
        return 0;
    }
    let mut n = p_in;
    let mut sign = 1i32;
    for _ in 0..64 {
        if a == 0 {
            return 0;
        }
        let tz = a.trailing_zeros();
        if (tz & 1) == 1 {
            let n8 = n & 7;
            if n8 == 3 || n8 == 5 {
                sign = -sign;
            }
        }
        a >>= tz;
        if a == 1 {
            return sign;
        }
        if (a & 3) == 3 && (n & 3) == 3 {
            sign = -sign;
        }
        let tmp = n % a;
        n = a;
        a = tmp;
    }
    0
}

/// Exact deterministic Miller-Rabin primality test for `u64`.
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
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = mod_pow_u64(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = ((u128::from(x) * u128::from(x)) % u128::from(n)) as u64;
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

pub fn mod_pow_u64(mut base: u64, mut exp: u64, modu: u64) -> u64 {
    let mut acc = 1u64;
    base %= modu;
    for _ in 0..64 {
        if exp == 0 {
            break;
        }
        if (exp & 1) == 1 {
            acc = ((u128::from(acc) * u128::from(base)) % u128::from(modu)) as u64;
        }
        base = ((u128::from(base) * u128::from(base)) % u128::from(modu)) as u64;
        exp >>= 1;
    }
    acc
}

/// Tonelli-Shanks square root mod odd prime `p`. Returns `Some(y)` with `y^2 == n mod p`.
pub fn sqrt_mod_p(n: u32, p: u32) -> Option<u32> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_u32(n, p) != 1 {
        return None;
    }
    if (p & 3) == 3 {
        return Some(mod_pow_u64(u64::from(n), u64::from((p + 1) >> 2), u64::from(p)) as u32);
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u32;
    for cand in 2..p {
        if legendre_u32(cand, p) == -1 {
            z = cand;
            break;
        }
    }
    let p64 = u64::from(p);
    let mut m = s;
    let mut c = mod_pow_u64(u64::from(z), u64::from(q), p64);
    let mut t = mod_pow_u64(u64::from(n), u64::from(q), p64);
    let mut r = mod_pow_u64(u64::from(n), u64::from((q + 1) >> 1), p64);
    for _ in 0..64 {
        if t == 1 {
            return Some(r as u32);
        }
        let mut i = 1u32;
        let mut t2 = (t * t) % p64;
        for step in 1..m {
            if t2 == 1 {
                i = step;
                break;
            }
            t2 = (t2 * t2) % p64;
        }
        let b = mod_pow_u64(c, 1u64 << (m - i - 1), p64);
        m = i;
        c = (b * b) % p64;
        t = (t * c) % p64;
        r = (r * b) % p64;
    }
    None
}

/// Affine point on short Weierstrass curve `y^2 = x^3 + a*x + b` over `F_p` (normal coords).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u32, u32),
}

/// Affine point in Montgomery coordinates for fast batched operations.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MontPoint {
    Inf,
    Affine(u32, u32),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u32,
    pub a: u32,
    pub b: u32,
    pub a_mont: u32,
    pub b_mont: u32,
    pub order: u32,
    pub gen: Point,
    pub mf: MontField,
}

impl Curve {
    pub fn new_unchecked(p: u32, a: u32, b: u32, order: u32, gen: Point) -> Self {
        let mf = MontField::new(p);
        Self {
            p,
            a,
            b,
            a_mont: mf.to_mont(a),
            b_mont: mf.to_mont(b),
            order,
            gen,
            mf,
        }
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let p64 = u64::from(self.p);
                let lhs = (u64::from(y) * u64::from(y)) % p64;
                let x2 = (u64::from(x) * u64::from(x)) % p64;
                let x3 = (x2 * u64::from(x)) % p64;
                let rhs = (x3 + u64::from(self.a) * u64::from(x) + u64::from(self.b)) % p64;
                lhs == rhs
            }
        }
    }

    pub fn to_mont_pt(&self, pt: Point) -> MontPoint {
        match pt {
            Point::Inf => MontPoint::Inf,
            Point::Affine(x, y) => MontPoint::Affine(self.mf.to_mont(x), self.mf.to_mont(y)),
        }
    }

    pub fn from_mont_pt(&self, pt: MontPoint) -> Point {
        match pt {
            MontPoint::Inf => Point::Inf,
            MontPoint::Affine(x, y) => Point::Affine(self.mf.from_mont(x), self.mf.from_mont(y)),
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, self.mf.neg(y)),
        }
    }

    pub fn add_mont(&self, p1: MontPoint, p2: MontPoint, ops: &mut OpCounter) -> MontPoint {
        match (p1, p2) {
            (MontPoint::Inf, q) => q,
            (q, MontPoint::Inf) => q,
            (MontPoint::Affine(x1, y1), MontPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 != y2 || y1 == 0 {
                        return MontPoint::Inf;
                    }
                    // Double
                    let x1_sq = self.mf.sqr(x1);
                    ops.sqr += 1;
                    let three_x1_sq = self.mf.add(self.mf.add(x1_sq, x1_sq), x1_sq);
                    let num = self.mf.add(three_x1_sq, self.a_mont);
                    let den = self.mf.add(y1, y1);
                    let inv_den = self.mf.inv_mont(den);
                    ops.inv += 1;
                    let lam = self.mf.mul(num, inv_den);
                    ops.mul += 1;
                    let lam2 = self.mf.sqr(lam);
                    ops.sqr += 1;
                    let x3 = self.mf.sub(self.mf.sub(lam2, x1), x1);
                    let y3 = self.mf.sub(self.mf.mul(lam, self.mf.sub(x1, x3)), y1);
                    ops.mul += 1;
                    MontPoint::Affine(x3, y3)
                } else {
                    let num = self.mf.sub(y2, y1);
                    let den = self.mf.sub(x2, x1);
                    let inv_den = self.mf.inv_mont(den);
                    ops.inv += 1;
                    let lam = self.mf.mul(num, inv_den);
                    ops.mul += 1;
                    let lam2 = self.mf.sqr(lam);
                    ops.sqr += 1;
                    let x3 = self.mf.sub(self.mf.sub(lam2, x1), x2);
                    let y3 = self.mf.sub(self.mf.mul(lam, self.mf.sub(x1, x3)), y1);
                    ops.mul += 1;
                    MontPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = OpCounter::default();
        self.from_mont_pt(self.add_mont(self.to_mont_pt(p1), self.to_mont_pt(p2), &mut dummy))
    }

    pub fn scalar_mul_mont(&self, pt: MontPoint, mut k: u32, ops: &mut OpCounter) -> MontPoint {
        let mut acc = MontPoint::Inf;
        let mut cur = pt;
        for _ in 0..32 {
            if k == 0 {
                break;
            }
            if (k & 1) == 1 {
                acc = self.add_mont(acc, cur, ops);
            }
            k >>= 1;
            if k != 0 {
                cur = self.add_mont(cur, cur, ops);
            }
        }
        acc
    }

    pub fn scalar_mul(&self, pt: Point, k: u32) -> Point {
        let mut dummy = OpCounter::default();
        self.from_mont_pt(self.scalar_mul_mont(self.to_mont_pt(pt), k, &mut dummy))
    }

    /// Batched affine addition `pts[i] <- pts[i] + deltas[i]` in Montgomery coordinates.
    /// Handles Inf, doubling, and inverse collisions cleanly via single-point fallback.
    pub fn batch_add_mont(
        &self,
        pts: &mut [MontPoint],
        deltas: &[MontPoint],
        dens: &mut [u32],
        invs: &mut [u32],
        ops: &mut OpCounter,
    ) {
        let n = pts.len();
        debug_assert_eq!(deltas.len(), n);
        debug_assert_eq!(dens.len(), n);
        debug_assert_eq!(invs.len(), n);

        let mut fallback_mask = [false; 64];
        let use_stack = n <= 64;
        let mut fallback_vec = if use_stack { Vec::new() } else { vec![false; n] };

        for i in 0..n {
            match (pts[i], deltas[i]) {
                (MontPoint::Affine(x1, _), MontPoint::Affine(x2, _)) if x1 != x2 => {
                    dens[i] = self.mf.sub(x2, x1);
                }
                _ => {
                    dens[i] = 0;
                    if use_stack {
                        fallback_mask[i] = true;
                    } else {
                        fallback_vec[i] = true;
                    }
                }
            }
        }
        self.mf.batch_inv_mont(dens, invs, ops);
        for i in 0..n {
            let is_fb = if use_stack {
                fallback_mask[i]
            } else {
                fallback_vec[i]
            };
            if is_fb {
                pts[i] = self.add_mont(pts[i], deltas[i], ops);
            } else if let (MontPoint::Affine(x1, y1), MontPoint::Affine(x2, y2)) =
                (pts[i], deltas[i])
            {
                let num = self.mf.sub(y2, y1);
                let lam = self.mf.mul(num, invs[i]);
                ops.mul += 1;
                let lam2 = self.mf.sqr(lam);
                ops.sqr += 1;
                let x3 = self.mf.sub(self.mf.sub(lam2, x1), x2);
                let y3 = self.mf.sub(self.mf.mul(lam, self.mf.sub(x1, x3)), y1);
                ops.mul += 1;
                pts[i] = MontPoint::Affine(x3, y3);
            }
        }
    }
}

/// Fast Hasse-interval BSGS order finder for a point `P` on `y^2 = x^3 + a x + b (mod p)`.
/// Returns `Some(order_cand)` in `[p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]` with `[order_cand]P = O`.
fn find_hasse_annihilator(curve: &Curve, pt: Point) -> Option<u32> {
    let p = curve.p;
    let bound = (2.0 * (f64::from(p)).sqrt()).ceil() as u32 + 2;
    let m = (f64::from(2 * bound + 1)).sqrt().ceil() as u32 + 1;

    let mut baby: HashMap<u32, (u32, u32)> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        match cur {
            Point::Inf => {
                baby.entry(u32::MAX).or_insert((0, j));
            }
            Point::Affine(x, y) => {
                baby.entry(x).or_insert((y, j));
            }
        }
        cur = curve.add(cur, pt);
    }

    let step = curve.scalar_mul(pt, m);
    let neg_step = curve.neg(step);
    let base = curve.scalar_mul(pt, p + 1);
    let mut gp_pos = base;
    let mut gp_neg = base;
    let max_i = (bound / m) + 2;

    for i in 0..=max_i {
        // Check gp_pos = [p + 1 + i*m]P == +-[j]P => [p + 1 + i*m -+ j]P = O
        for &(gp, sign_i) in &[(gp_pos, 1i64), (gp_neg, -1i64)] {
            if i == 0 && sign_i < 0 {
                continue;
            }
            let key = match gp {
                Point::Inf => u32::MAX,
                Point::Affine(x, _) => x,
            };
            if let Some(&(by, j)) = baby.get(&key) {
                let ord_cand = match gp {
                    Point::Inf => (i64::from(p) + 1 + sign_i * i64::from(i) * i64::from(m)) as u32,
                    Point::Affine(_, gy) => {
                        if gy == by {
                            (i64::from(p) + 1 + sign_i * i64::from(i) * i64::from(m)
                                - i64::from(j)) as u32
                        } else {
                            (i64::from(p) + 1 + sign_i * i64::from(i) * i64::from(m)
                                + i64::from(j)) as u32
                        }
                    }
                };
                if ord_cand > 1 && curve.scalar_mul(pt, ord_cand) == Point::Inf {
                    return Some(ord_cand);
                }
            }
        }
        gp_pos = curve.add(gp_pos, step);
        gp_neg = curve.add(gp_neg, neg_step);
    }
    None
}

/// Deterministically sample a certified ordinary prime-order short-Weierstrass curve `E/F_p`
/// with `p` in `[2^(bits-1), 2^bits)`, `N = #E(F_p)` prime, `N != p`, `j(E) not in {0, 1728}`.
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    assert!((8..=26).contains(&bits));
    let lo = 1u32 << (bits - 1);
    let span = 1u32 << (bits - 1);

    for _ in 0..200_000 {
        let mut p = lo + (rng.next_u32_range(span) | 1);
        if p < 17 {
            p = 17;
        }
        if !is_prime_u64(u64::from(p)) {
            continue;
        }
        // Reject j = 0 (a = 0) and j = 1728 (b = 0)
        let a = 1 + rng.next_u32_range(p - 1);
        let b = 1 + rng.next_u32_range(p - 1);
        let p64 = u64::from(p);
        let a3 = (((u64::from(a) * u64::from(a)) % p64) * u64::from(a)) % p64;
        let b2 = (u64::from(b) * u64::from(b)) % p64;
        let disc = (4 * a3 + 27 * b2) % p64;
        if disc == 0 {
            continue;
        }
        // Find a random point P on E
        let mut pt_opt = None;
        for _ in 0..64 {
            let x = rng.next_u32_range(p);
            let rhs = ((((u64::from(x) * u64::from(x)) % p64) * u64::from(x)) % p64
                + u64::from(a) * u64::from(x)
                + u64::from(b))
                % p64;
            if rhs == 0 {
                continue;
            }
            if let Some(y) = sqrt_mod_p(rhs as u32, p) {
                if y != 0 {
                    pt_opt = Some(Point::Affine(x, y));
                    break;
                }
            }
        }
        let Some(pt) = pt_opt else { continue };
        let probe = Curve::new_unchecked(p, a, b, 0, pt);
        let Some(n_cand) = find_hasse_annihilator(&probe, pt) else {
            continue;
        };
        // Certify ordinary prime order: N prime, N != p, N > 4*sqrt(p) + 1 (unique in Hasse interval)
        let hasse_width = (4.0 * f64::from(p).sqrt()).ceil() as u32 + 2;
        if n_cand == p || n_cand <= hasse_width || !is_prime_u64(u64::from(n_cand)) {
            continue;
        }
        // Verify P has exact order n_cand
        if probe.scalar_mul(pt, n_cand) == Point::Inf && pt != Point::Inf {
            return Curve::new_unchecked(p, a, b, n_cand, pt);
        }
    }
    panic!("failed to generate prime-order curve for {bits} bits within iteration bound");
}

/// Deterministically sample a certified cofactor-2 short-Weierstrass curve `E_2/F_p` of cyclic
/// order `2 * N_0` (`N_0` odd prime) with unique rational 2-torsion point `(e1, 0)` and full-order
/// generator `P_2` satisfying `legendre(x(P_2) - e1, p) == -1` (genuine 2-descent Kummer leak!).
pub fn generate_cofactor2_curve(bits: u32, rng: &mut SplitMix64) -> (Curve, u32) {
    assert!((10..=26).contains(&bits));
    let lo = 1u32 << (bits - 1);
    let span = 1u32 << (bits - 1);

    for _ in 0..300_000 {
        let p = lo + (rng.next_u32_range(span) | 1);
        if p < 17 || !is_prime_u64(u64::from(p)) {
            continue;
        }
        let p64 = u64::from(p);
        let e1 = 1 + rng.next_u32_range(p - 1);
        let a = 1 + rng.next_u32_range(p - 1);
        // Set b = -(e1^3 + a * e1) mod p so (e1, 0) is a 2-torsion point
        let e1_2 = (u64::from(e1) * u64::from(e1)) % p64;
        let e1_3 = (e1_2 * u64::from(e1)) % p64;
        let val = (e1_3 + u64::from(a) * u64::from(e1)) % p64;
        let b = if val == 0 { 0 } else { (p64 - val) as u32 };
        if b == 0 {
            continue;
        }
        // Check cubic = (x - e1)(x^2 + e1*x + (e1^2 + a)) has irreducible quadratic factor:
        // discriminant of quadratic is e1^2 - 4(e1^2 + a) = -3*e1^2 - 4*a mod p must be non-square!
        let qdisc = (p64 + p64 - ((3 * e1_2 + 4 * u64::from(a)) % p64)) % p64;
        if qdisc == 0 || legendre_u32(qdisc as u32, p) != -1 {
            continue;
        }
        // Find a point P2 with legendre(x(P2) - e1, p) == -1 so P2 is outside 2*E_2(F_p)
        let mut pt_opt = None;
        for _ in 0..64 {
            let x = rng.next_u32_range(p);
            if x == e1 {
                continue;
            }
            let dx = if x >= e1 { x - e1 } else { x + p - e1 };
            if legendre_u32(dx, p) != -1 {
                continue;
            }
            let rhs = ((((u64::from(x) * u64::from(x)) % p64) * u64::from(x)) % p64
                + u64::from(a) * u64::from(x)
                + u64::from(b))
                % p64;
            if let Some(y) = sqrt_mod_p(rhs as u32, p) {
                if y != 0 {
                    pt_opt = Some(Point::Affine(x, y));
                    break;
                }
            }
        }
        let Some(pt) = pt_opt else { continue };
        let probe = Curve::new_unchecked(p, a, b, 0, pt);
        let Some(m_cand) = find_hasse_annihilator(&probe, pt) else {
            continue;
        };
        if (m_cand & 1) != 0 {
            continue;
        }
        let n0 = m_cand >> 1;
        let hasse_width = (4.0 * f64::from(p).sqrt()).ceil() as u32 + 2;
        if n0 <= hasse_width || !is_prime_u64(u64::from(n0)) {
            continue;
        }
        // Certify [n0]P2 == (e1, 0) and [2]P2 != O and [2*n0]P2 == O
        if probe.scalar_mul(pt, n0) == Point::Affine(e1, 0)
            && probe.scalar_mul(pt, 2) != Point::Inf
            && probe.scalar_mul(pt, m_cand) == Point::Inf
        {
            return (Curve::new_unchecked(p, a, b, m_cand, pt), e1);
        }
    }
    panic!("failed to generate cofactor-2 curve for {bits} bits within iteration bound");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_mont_field_and_batch_inv() {
        let mf = MontField::new(65521);
        let a = mf.to_mont(12345);
        let b = mf.to_mont(54321);
        let prod = mf.from_mont(mf.mul(a, b));
        assert_eq!(prod, ((12345u64 * 54321u64) % 65521) as u32);
        let inv_a = mf.inv_mont(a);
        assert_eq!(mf.from_mont(mf.mul(a, inv_a)), 1);

        let inputs: Vec<u32> = (1..200).map(|x| mf.to_mont(x * 7 % 65521)).collect();
        let mut out = vec![0u32; inputs.len()];
        let mut ops = OpCounter::default();
        mf.batch_inv_mont(&inputs, &mut out, &mut ops);
        assert_eq!(ops.inv, 1);
        for (x, inv_x) in inputs.iter().zip(out.iter()) {
            if *x != 0 {
                assert_eq!(mf.from_mont(mf.mul(*x, *inv_x)), 1);
            }
        }
    }

    #[test]
    fn test_prime_and_cofactor2_curve_generation() {
        let mut rng = SplitMix64::new(0x1234_5678);
        let c = generate_prime_order_curve(12, &mut rng);
        assert!(is_prime_u64(u64::from(c.order)));
        assert!(c.is_on_curve(c.gen));
        assert_eq!(c.scalar_mul(c.gen, c.order), Point::Inf);
        assert_ne!(c.scalar_mul(c.gen, c.order - 1), Point::Inf);

        let (c2, e1) = generate_cofactor2_curve(14, &mut rng);
        assert_eq!(c2.order % 2, 0);
        assert!(is_prime_u64(u64::from(c2.order / 2)));
        assert_eq!(c2.scalar_mul(c2.gen, c2.order / 2), Point::Affine(e1, 0));
        // Verify genuine 2-descent Kummer Legendre leak on first 50 multiples:
        for k in 1..50u32 {
            if let Point::Affine(x, _) = c2.scalar_mul(c2.gen, k) {
                let dx = (x + c2.p - e1) % c2.p;
                let expected = if (k & 1) == 0 { 1 } else { -1 };
                assert_eq!(legendre_u32(dx, c2.p), expected);
            }
        }
    }
}
