//! Zero-dependency arithmetic over `F_p`, `Z/p^r Z` (`u128`), extension fields `F_{p^k}`,
//! Short Weierstrass elliptic curves (affine `F_p`, complete Renes-Costello-Batina projective
//! `Z/p^r Z`), deterministic SplitMix64 PRNG, and batched `W = 16` cycle-free Pollard rho.

use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    #[must_use]
    pub const fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        for _ in 0..64 {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
        self.next_u64() % bound
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub group_ops: u64,
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
}

impl OpCounter {
    #[must_use]
    pub const fn ops30(&self) -> u64 {
        self.fp_mul + self.fp_sqr + 30 * self.fp_inv
    }
}

// ============================================================================
// Exact `u64` Modular Arithmetic (mod prime `p`)
// ============================================================================

#[must_use]
pub const fn add_mod_u64(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (p as u128)) as u64
}

#[must_use]
pub const fn sub_mod_u64(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[must_use]
pub const fn neg_mod_u64(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - (a % p)
    }
}

#[must_use]
pub const fn mul_mod_u64(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

#[must_use]
pub fn pow_mod_u64(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    for _ in 0..64 {
        if exp == 0 {
            break;
        }
        if (exp & 1) == 1 {
            acc = mul_mod_u64(acc, base, p);
        }
        base = mul_mod_u64(base, base, p);
        exp >>= 1;
    }
    acc
}

#[must_use]
pub fn inv_mod_u64(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return Some(0);
    }
    let a0 = a % m;
    if a0 == 0 {
        return None;
    }
    let mut r0 = m as i128;
    let mut r1 = a0 as i128;
    let mut t0 = 0i128;
    let mut t1 = 1i128;
    for _ in 0..128 {
        if r1 == 0 {
            break;
        }
        let q = r0 / r1;
        let r2 = r0 - q * r1;
        r0 = r1;
        r1 = r2;
        let t2 = t0 - q * t1;
        t0 = t1;
        t1 = t2;
    }
    if r0 != 1 {
        return None;
    }
    Some(t0.rem_euclid(m as i128) as u64)
}

#[must_use]
pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    for _ in 0..128 {
        if b == 0 {
            return a;
        }
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

#[must_use]
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &q in &SMALL {
        if n == q {
            return true;
        }
        if n.is_multiple_of(q) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    for _ in 0..64 {
        if (d & 1) == 0 {
            d >>= 1;
            s += 1;
        } else {
            break;
        }
    }
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a in &BASES {
        if a % n == 0 {
            continue;
        }
        let mut x = pow_mod_u64(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod_u64(x, x, n);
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

#[must_use]
pub fn legendre_u64(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    if pow_mod_u64(a, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}

#[must_use]
pub fn mod_sqrt_u64(n: u64, p: u64) -> Option<u64> {
    let a = n % p;
    if a == 0 {
        return Some(0);
    }
    if legendre_u64(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod_u64(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    for _ in 0..64 {
        if (q & 1) == 0 {
            q >>= 1;
            s += 1;
        } else {
            break;
        }
    }
    let mut z = 2u64;
    for cand in 2..p {
        if legendre_u64(cand, p) == -1 {
            z = cand;
            break;
        }
    }
    let mut m = s;
    let mut c = pow_mod_u64(z, q, p);
    let mut t = pow_mod_u64(a, q, p);
    let mut r = pow_mod_u64(a, q.div_ceil(2), p);
    for _ in 0..128 {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut t2 = mul_mod_u64(t, t, p);
        for _ in 0..64 {
            if i >= m || t2 == 1 {
                break;
            }
            t2 = mul_mod_u64(t2, t2, p);
            i += 1;
        }
        let b = pow_mod_u64(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod_u64(b, b, p);
        t = mul_mod_u64(t, c, p);
        r = mul_mod_u64(r, b, p);
    }
    None
}

// ============================================================================
// Exact `u128` Modular Arithmetic (mod `p^r < 2^127`)
// ============================================================================

#[must_use]
pub const fn add_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    let ar = if a >= m { a % m } else { a };
    let br = if b >= m { b % m } else { b };
    if ar >= m - br {
        ar - (m - br)
    } else {
        ar + br
    }
}

#[must_use]
pub const fn sub_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    let ar = if a >= m { a % m } else { a };
    let br = if b >= m { b % m } else { b };
    if ar >= br {
        ar - br
    } else {
        m - (br - ar)
    }
}

#[must_use]
pub const fn neg_mod_u128(a: u128, m: u128) -> u128 {
    let ar = if a >= m { a % m } else { a };
    if ar == 0 {
        0
    } else {
        m - ar
    }
}

#[must_use]
pub fn mul_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    debug_assert!(m > 0 && m < (1u128 << 127));
    let ar = if a >= m { a % m } else { a };
    let br = if b >= m { b % m } else { b };
    if m <= (u64::MAX as u128) {
        return (ar * br) % m;
    }
    let a0 = ar as u64 as u128;
    let a1 = ar >> 64;
    let b0 = br as u64 as u128;
    let b1 = br >> 64;

    let p00 = a0 * b0;
    let p01 = a0 * b1;
    let p10 = a1 * b0;
    let p11 = a1 * b1;

    let mid = (p00 >> 64) + (p01 as u64 as u128) + (p10 as u64 as u128);
    let lo = (p00 as u64 as u128) | (mid << 64);
    let hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64);

    let mut rem = hi % m;
    for bit in (0..128).rev() {
        rem = (rem << 1) | ((lo >> bit) & 1);
        if rem >= m {
            rem -= m;
        }
    }
    rem
}

#[must_use]
pub fn inv_mod_u128(a: u128, m: u128) -> Option<u128> {
    if m <= 1 {
        return Some(0);
    }
    let a0 = a % m;
    if a0 == 0 {
        return None;
    }
    let mut r0: u128 = m;
    let mut r1: u128 = a0;
    let mut t0_pos = true;
    let mut t0: u128 = 0;
    let mut t1_pos = true;
    let mut t1: u128 = 1;
    for _ in 0..256 {
        if r1 == 0 {
            break;
        }
        let q = r0 / r1;
        let r2 = r0 % r1;
        r0 = r1;
        r1 = r2;
        let qt1 = mul_mod_u128(q % m, t1 % m, m);
        let t0_mod = if t0_pos {
            t0 % m
        } else {
            neg_mod_u128(t0 % m, m)
        };
        let qt1_mod = if t1_pos {
            qt1
        } else {
            neg_mod_u128(qt1, m)
        };
        let t2_mod = sub_mod_u128(t0_mod, qt1_mod, m);
        t0_pos = t1_pos;
        t0 = t1;
        t1_pos = true;
        t1 = t2_mod;
    }
    if r0 != 1 {
        return None;
    }
    let res = if t0_pos {
        t0 % m
    } else {
        neg_mod_u128(t0 % m, m)
    };
    Some(res)
}

#[must_use]
pub fn pow_u128_exact(p: u64, r: u32) -> u128 {
    let mut acc = 1u128;
    for _ in 0..r {
        acc = acc.checked_mul(p as u128).expect("p^r fits in u128");
    }
    acc
}

#[must_use]
pub fn trunc_vp_u128(mut val: u128, p: u64, r: u32) -> u32 {
    let pr = pow_u128_exact(p, r);
    val %= pr;
    if val == 0 {
        return r;
    }
    let pu = p as u128;
    let mut v = 0u32;
    for _ in 0..r {
        if val.is_multiple_of(pu) {
            val /= pu;
            v += 1;
        } else {
            break;
        }
    }
    v
}

// ============================================================================
// Elliptic Curves over `F_p` (Short Weierstrass `y^2 = x^3 + a*x + b`)
// ============================================================================

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub enum FpPoint {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
pub struct FpCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

impl FpCurve {
    #[must_use]
    pub fn j_invariant(&self) -> u64 {
        let p = self.p;
        let a3 = mul_mod_u64(mul_mod_u64(self.a, self.a, p), self.a, p);
        let b2 = mul_mod_u64(self.b, self.b, p);
        let disc = add_mod_u64(mul_mod_u64(4 % p, a3, p), mul_mod_u64(27 % p, b2, p), p);
        let num = mul_mod_u64(1728 % p, mul_mod_u64(4 % p, a3, p), p);
        mul_mod_u64(num, inv_mod_u64(disc, p).expect("nonsingular"), p)
    }

    #[must_use]
    pub fn is_on_curve(&self, pt: FpPoint) -> bool {
        match pt {
            FpPoint::Infinity => true,
            FpPoint::Affine { x, y } => {
                let p = self.p;
                let lhs = mul_mod_u64(y, y, p);
                let x2 = mul_mod_u64(x, x, p);
                let rhs = add_mod_u64(
                    add_mod_u64(mul_mod_u64(x2, x, p), mul_mod_u64(self.a, x, p), p),
                    self.b,
                    p,
                );
                lhs == rhs
            }
        }
    }

    #[must_use]
    pub const fn neg(&self, pt: FpPoint) -> FpPoint {
        match pt {
            FpPoint::Infinity => FpPoint::Infinity,
            FpPoint::Affine { x, y } => FpPoint::Affine {
                x,
                y: neg_mod_u64(y, self.p),
            },
        }
    }

    #[must_use]
    pub fn add(&self, p1: FpPoint, p2: FpPoint, ops: &mut OpCounter) -> FpPoint {
        let (x1, y1) = match p1 {
            FpPoint::Infinity => return p2,
            FpPoint::Affine { x, y } => (x, y),
        };
        let (x2, y2) = match p2 {
            FpPoint::Infinity => return p1,
            FpPoint::Affine { x, y } => (x, y),
        };
        let p = self.p;
        ops.group_ops += 1;
        let lam = if x1 == x2 {
            if add_mod_u64(y1, y2, p) == 0 {
                return FpPoint::Infinity;
            }
            ops.fp_sqr += 1;
            ops.fp_mul += 2;
            ops.fp_inv += 1;
            let num = add_mod_u64(mul_mod_u64(3 % p, mul_mod_u64(x1, x1, p), p), self.a, p);
            let den = inv_mod_u64(add_mod_u64(y1, y1, p), p).expect("2y invertible");
            mul_mod_u64(num, den, p)
        } else {
            ops.fp_mul += 1;
            ops.fp_inv += 1;
            let num = sub_mod_u64(y2, y1, p);
            let den = inv_mod_u64(sub_mod_u64(x2, x1, p), p).expect("x2-x1 invertible");
            mul_mod_u64(num, den, p)
        };
        ops.fp_sqr += 1;
        ops.fp_mul += 1;
        let x3 = sub_mod_u64(sub_mod_u64(mul_mod_u64(lam, lam, p), x1, p), x2, p);
        let y3 = sub_mod_u64(mul_mod_u64(lam, sub_mod_u64(x1, x3, p), p), y1, p);
        FpPoint::Affine { x: x3, y: y3 }
    }

    #[must_use]
    pub fn smul(&self, mut k: u64, pt: FpPoint, ops: &mut OpCounter) -> FpPoint {
        let mut acc = FpPoint::Infinity;
        let mut base = pt;
        for _ in 0..64 {
            if k == 0 {
                break;
            }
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
}

#[must_use]
pub fn direct_point_count_fp(p: u64, a: u64, b: u64) -> u64 {
    let mut cnt = 1u64;
    for x in 0..p {
        let x2 = mul_mod_u64(x, x, p);
        let rhs = add_mod_u64(
            add_mod_u64(mul_mod_u64(x2, x, p), mul_mod_u64(a, x, p), p),
            b,
            p,
        );
        if rhs == 0 {
            cnt += 1;
        } else if legendre_u64(rhs, p) == 1 {
            cnt += 2;
        }
    }
    cnt
}

#[must_use]
pub fn find_first_point_fp(p: u64, a: u64, b: u64) -> Option<FpPoint> {
    for x in 1..p.min(512) {
        let x2 = mul_mod_u64(x, x, p);
        let rhs = add_mod_u64(
            add_mod_u64(mul_mod_u64(x2, x, p), mul_mod_u64(a, x, p), p),
            b,
            p,
        );
        if rhs != 0 {
            if let Some(y) = mod_sqrt_u64(rhs, p) {
                return Some(FpPoint::Affine {
                    x,
                    y: y.min(p - y),
                });
            }
        }
    }
    None
}

#[must_use]
fn isqrt_u64(n: u64) -> u64 {
    (n as f64).sqrt().floor() as u64
}

/// Certify if `(p, a, b)` (`p >= 11`, `a != 0, b != 0`) has ordinary prime order `N != p`,
/// returning `(FpCurve, generator P)`.
#[must_use]
pub fn certify_ordinary_prime_order(p: u64, a: u64, b: u64) -> Option<(FpCurve, FpPoint)> {
    if a == 0 || b == 0 {
        return None;
    }
    let a3 = mul_mod_u64(mul_mod_u64(a, a, p), a, p);
    let b2 = mul_mod_u64(b, b, p);
    let disc = add_mod_u64(mul_mod_u64(4 % p, a3, p), mul_mod_u64(27 % p, b2, p), p);
    if disc == 0 {
        return None;
    }
    let gen = find_first_point_fp(p, a, b)?;
    let probe = FpCurve { p, a, b, order: 0 };
    if !probe.is_on_curve(gen) {
        return None;
    }
    let mut dummy = OpCounter::default();
    if p < 2048 {
        let count = direct_point_count_fp(p, a, b);
        if count != p
            && count != p + 1
            && is_prime_u64(count)
            && probe.smul(count, gen, &mut dummy) == FpPoint::Infinity
        {
            return Some((
                FpCurve {
                    p,
                    a,
                    b,
                    order: count,
                },
                gen,
            ));
        }
        return None;
    }
    // BSGS in the Hasse interval [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]
    let bound = 2 * (isqrt_u64(p) + 1);
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let m = isqrt_u64(hi - lo + 1) + 1;

    let mut table: HashMap<FpPoint, u64> = HashMap::with_capacity(m as usize + 4);
    let mut cur = FpPoint::Infinity;
    for j in 0..m {
        table.entry(probe.neg(cur)).or_insert(j);
        cur = probe.add(cur, gen, &mut dummy);
    }
    let step = cur; // +[m] gen
    let mut gamma = probe.smul(lo, gen, &mut dummy);
    let mut found_order = None;
    for i in 0..=(m + 2) {
        if let Some(&j) = table.get(&gamma) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi && cand != p && cand != p + 1 && is_prime_u64(cand) {
                found_order = Some(cand);
                break;
            }
        }
        gamma = probe.add(gamma, step, &mut dummy);
    }
    let order = found_order?;
    if probe.smul(order, gen, &mut dummy) != FpPoint::Infinity {
        return None;
    }
    Some((FpCurve { p, a, b, order }, gen))
}

/// Exact group order `#E(F_p)` via BSGS (for curves with odd order / general `E(Q)` reductions).
#[must_use]
pub fn count_order_bsgs_odd(p: u64, a: u64, b: u64) -> Option<u64> {
    if p < 2048 {
        let c = direct_point_count_fp(p, a, b);
        return if (c & 1) == 1 { Some(c) } else { None };
    }
    let gen = find_first_point_fp(p, a, b)?;
    let probe = FpCurve { p, a, b, order: 0 };
    if !probe.is_on_curve(gen) {
        return None;
    }
    let mut dummy = OpCounter::default();
    let bound = 2 * (isqrt_u64(p) + 1);
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let m = isqrt_u64(hi - lo + 1) + 1;
    let mut table: HashMap<FpPoint, u64> = HashMap::with_capacity(m as usize + 4);
    let mut cur = FpPoint::Infinity;
    for j in 0..m {
        table.entry(probe.neg(cur)).or_insert(j);
        cur = probe.add(cur, gen, &mut dummy);
    }
    let step = cur;
    let mut gamma = probe.smul(lo, gen, &mut dummy);
    let mut candidates = Vec::new();
    for i in 0..=(m + 2) {
        if let Some(&j) = table.get(&gamma) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi {
                candidates.push(cand);
            }
        }
        gamma = probe.add(gamma, step, &mut dummy);
    }
    if candidates.len() != 1 {
        return None;
    }
    let ord = candidates[0];
    if (ord & 1) == 0 {
        return None;
    }
    // Check quadratic twist doesn't have 2-torsion: wait, if ord is unique in Hasse interval
    // and odd, then #E(F_p) = ord is odd!
    Some(ord)
}

// ============================================================================
// Complete Projective Curve Arithmetic over `Z / p^r Z` (Renes-Costello-Batina)
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct ZModPrPoint {
    pub x: u128,
    pub y: u128,
    pub z: u128,
}

#[derive(Clone, Copy, Debug)]
pub struct ZModPrCurve {
    pub p: u64,
    pub r: u32,
    pub modulus: u128,
    pub a: u128,
    pub b: u128,
    pub b3: u128,
    pub a_sq: u128,
}

impl ZModPrCurve {
    #[must_use]
    pub fn new(p: u64, r: u32, a_mod: u128, b_mod: u128) -> Self {
        let modulus = pow_u128_exact(p, r);
        let a = a_mod % modulus;
        let b = b_mod % modulus;
        let b3 = mul_mod_u128(3 % modulus, b, modulus);
        let a_sq = mul_mod_u128(a, a, modulus);
        Self {
            p,
            r,
            modulus,
            a,
            b,
            b3,
            a_sq,
        }
    }

    #[must_use]
    pub const fn infinity(&self) -> ZModPrPoint {
        ZModPrPoint { x: 0, y: 1, z: 0 }
    }

    #[must_use]
    pub const fn neg(&self, pt: ZModPrPoint) -> ZModPrPoint {
        ZModPrPoint {
            x: pt.x,
            y: neg_mod_u128(pt.y, self.modulus),
            z: pt.z,
        }
    }

    #[must_use]
    pub fn is_on_curve(&self, pt: ZModPrPoint) -> bool {
        let m = self.modulus;
        let y2 = mul_mod_u128(pt.y, pt.y, m);
        let lhs = mul_mod_u128(y2, pt.z, m);
        let x2 = mul_mod_u128(pt.x, pt.x, m);
        let x3 = mul_mod_u128(x2, pt.x, m);
        let z2 = mul_mod_u128(pt.z, pt.z, m);
        let z3 = mul_mod_u128(z2, pt.z, m);
        let rhs = add_mod_u128(
            add_mod_u128(x3, mul_mod_u128(self.a, mul_mod_u128(pt.x, z2, m), m), m),
            mul_mod_u128(self.b, z3, m),
            m,
        );
        lhs == rhs
    }

    #[must_use]
    pub fn add(&self, p1: ZModPrPoint, p2: ZModPrPoint) -> ZModPrPoint {
        let m = self.modulus;
        let x1x2 = mul_mod_u128(p1.x, p2.x, m);
        let y1y2 = mul_mod_u128(p1.y, p2.y, m);
        let z1z2 = mul_mod_u128(p1.z, p2.z, m);

        let xy = sub_mod_u128(
            mul_mod_u128(
                add_mod_u128(p1.x, p1.y, m),
                add_mod_u128(p2.x, p2.y, m),
                m,
            ),
            add_mod_u128(x1x2, y1y2, m),
            m,
        );
        let xz = sub_mod_u128(
            mul_mod_u128(
                add_mod_u128(p1.x, p1.z, m),
                add_mod_u128(p2.x, p2.z, m),
                m,
            ),
            add_mod_u128(x1x2, z1z2, m),
            m,
        );
        let yz = sub_mod_u128(
            mul_mod_u128(
                add_mod_u128(p1.y, p1.z, m),
                add_mod_u128(p2.y, p2.z, m),
                m,
            ),
            add_mod_u128(y1y2, z1z2, m),
            m,
        );

        let u = add_mod_u128(
            mul_mod_u128(self.a, xz, m),
            mul_mod_u128(self.b3, z1z2, m),
            m,
        );
        let yp = add_mod_u128(y1y2, u, m);
        let ym = sub_mod_u128(y1y2, u, m);
        let v = sub_mod_u128(
            add_mod_u128(
                mul_mod_u128(self.a, x1x2, m),
                mul_mod_u128(self.b3, xz, m),
                m,
            ),
            mul_mod_u128(self.a_sq, z1z2, m),
            m,
        );
        let x1x2_3 = add_mod_u128(x1x2, add_mod_u128(x1x2, x1x2, m), m);
        let w = add_mod_u128(x1x2_3, mul_mod_u128(self.a, z1z2, m), m);

        let x3 = sub_mod_u128(mul_mod_u128(xy, ym, m), mul_mod_u128(yz, v, m), m);
        let y3 = add_mod_u128(mul_mod_u128(ym, yp, m), mul_mod_u128(w, v, m), m);
        let z3 = add_mod_u128(mul_mod_u128(yz, yp, m), mul_mod_u128(xy, w, m), m);
        ZModPrPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    #[must_use]
    pub fn smul(&self, mut k: u64, pt: ZModPrPoint) -> ZModPrPoint {
        let mut acc = self.infinity();
        let mut base = pt;
        for _ in 0..64 {
            if k == 0 {
                break;
            }
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base);
            }
        }
        acc
    }

    /// Hensel-lift an `F_p` point `(x0, y0)` (`y0 != 0 mod p`) to `(x_lift : y_lift : 1)` on `E(Z/p^r Z)`.
    #[must_use]
    pub fn hensel_lift_with_x(&self, x_lift: u128, y0: u64) -> ZModPrPoint {
        let m = self.modulus;
        let x = x_lift % m;
        let x2 = mul_mod_u128(x, x, m);
        let rhs = add_mod_u128(
            add_mod_u128(mul_mod_u128(x2, x, m), mul_mod_u128(self.a, x, m), m),
            self.b,
            m,
        );
        let mut y = (y0 as u128) % m;
        // Newton iteration y <- y - (y^2 - rhs) / (2y) mod p^r (converges quadratically: 4 steps >= p^16)
        for _ in 0..6 {
            let y2 = mul_mod_u128(y, y, m);
            let f = sub_mod_u128(y2, rhs, m);
            if f == 0 {
                break;
            }
            let two_y = add_mod_u128(y, y, m);
            let inv_2y = inv_mod_u128(two_y, m).expect("2y unit mod p^r");
            y = sub_mod_u128(y, mul_mod_u128(f, inv_2y, m), m);
        }
        let pt = ZModPrPoint { x, y, z: 1 };
        debug_assert!(self.is_on_curve(pt));
        pt
    }

    /// Scalar-blind Hensel canonical `N`-torsion projection `S_hat = S_0 - [N^{-1} mod p^{r-1}]([N] S_0)`
    /// for ordinary prime-to-`p` order `N` (`gcd(N, p) = 1`).
    #[must_use]
    pub fn canonical_torsion_lift(&self, n_order: u64, x0: u64, y0: u64) -> ZModPrPoint {
        let s0 = self.hensel_lift_with_x(x0 as u128, y0);
        let ns0 = self.smul(n_order, s0);
        let pr_minus_1 = pow_u128_exact(self.p, self.r - 1);
        let inv_n = inv_mod_u128((n_order as u128) % pr_minus_1, pr_minus_1)
            .expect("gcd(N, p) = 1");
        // Since ns0 lies in the formal kernel E_1(Z/p^r Z) of order p^{r-1},
        // we compute [inv_n] ns0 via u128 double-and-add.
        let mut corr = self.infinity();
        let mut base = ns0;
        let mut k = inv_n;
        for _ in 0..128 {
            if k == 0 {
                break;
            }
            if (k & 1) == 1 {
                corr = self.add(corr, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base);
            }
        }
        self.add(s0, self.neg(corr))
    }

    /// Extract formal-group uniformizer `z(R) = -X / Y mod p^{target_r}` for `R in E_1(Z/p^r Z)`.
    #[must_use]
    pub fn formal_uniformizer(&self, pt: ZModPrPoint, target_r: u32) -> u128 {
        let tm = pow_u128_exact(self.p, target_r);
        let x = pt.x % tm;
        let y = pt.y % tm;
        let inv_y = inv_mod_u128(y, tm).expect("Y unit at O");
        neg_mod_u128(mul_mod_u128(x, inv_y, tm), tm)
    }

    /// Evaluate exact formal-group Coleman logarithm `log_E(z) = z + (2a/5) z^5 + (3b/7) z^7 mod p^{target_r}`.
    #[must_use]
    pub fn formal_log(&self, z: u128, target_r: u32) -> u128 {
        let tm = pow_u128_exact(self.p, target_r);
        let zm = z % tm;
        let mut acc = zm;
        if self.p > 5 {
            let z2 = mul_mod_u128(zm, zm, tm);
            let z4 = mul_mod_u128(z2, z2, tm);
            let z5 = mul_mod_u128(z4, zm, tm);
            let inv5 = inv_mod_u128(5, tm).expect("5 unit");
            let c5 = mul_mod_u128(mul_mod_u128(2, self.a % tm, tm), inv5, tm);
            acc = add_mod_u128(acc, mul_mod_u128(c5, z5, tm), tm);
            if self.p > 7 {
                let z7 = mul_mod_u128(z5, z2, tm);
                let inv7 = inv_mod_u128(7, tm).expect("7 unit");
                let c7 = mul_mod_u128(mul_mod_u128(3, self.b % tm, tm), inv7, tm);
                acc = add_mod_u128(acc, mul_mod_u128(c7, z7, tm), tm);
            }
        }
        acc
    }

    /// Evaluate exact Coleman integral `I_Col(S) = N^{-1} * log_E(z([N] S)) mod p^{target_r}`
    /// on an ordinary curve (`gcd(N, p) = 1`).
    #[must_use]
    pub fn coleman_integral_ordinary(&self, n_order: u64, pt: ZModPrPoint, target_r: u32) -> u128 {
        let tm = pow_u128_exact(self.p, target_r);
        let n_pt = self.smul(n_order, pt);
        let z = self.formal_uniformizer(n_pt, target_r);
        let lg = self.formal_log(z, target_r);
        let inv_n = inv_mod_u128((n_order as u128) % tm, tm).expect("gcd(N, p) = 1");
        mul_mod_u128(inv_n, lg, tm)
    }
}

// ============================================================================
// Batched `W = 16` Cycle-Free Pollard Rho over `F_p`
// ============================================================================

/// Batch-invert `vals` modulo `p` using Montgomery's trick, charging exact `fp_mul` and `fp_inv`.
#[must_use]
pub fn batch_invert_mod_u64(vals: &[u64], p: u64, ops: &mut OpCounter) -> Option<Vec<u64>> {
    let n = vals.len();
    if n == 0 {
        return Some(Vec::new());
    }
    let mut prefix = Vec::with_capacity(n);
    let mut acc = 1u64;
    for &v in vals {
        if v == 0 {
            return None;
        }
        acc = mul_mod_u64(acc, v, p);
        prefix.push(acc);
    }
    ops.fp_mul += (n.saturating_sub(1)) as u64;
    ops.fp_inv += 1;
    let mut inv_all = inv_mod_u64(acc, p)?;
    let mut out = vec![0u64; n];
    for i in (1..n).rev() {
        out[i] = mul_mod_u64(inv_all, prefix[i - 1], p);
        inv_all = mul_mod_u64(inv_all, vals[i], p);
    }
    ops.fp_mul += (2 * n.saturating_sub(2)) as u64;
    out[0] = inv_all;
    Some(out)
}

/// Cold batched `W = 16` cycle-free Pollard rho solving `[x] P == Q` on prime-order `E(F_p)[N]`.
#[must_use]
pub fn solve_cyclefree_pollard_rho_w16(
    curve: &FpCurve,
    gen: FpPoint,
    target: FpPoint,
    walk_seed: u64,
) -> (u64, OpCounter, u64) {
    const W: usize = 16;
    const BRANCHES: usize = 16;
    let n = curve.order;
    let p = curve.p;
    let mut ops = OpCounter::default();
    let mut rng = SplitMix64::new(walk_seed);

    let mut step_pts = [FpPoint::Infinity; BRANCHES];
    let mut step_a = [0u64; BRANCHES];
    let mut step_b = [0u64; BRANCHES];
    for i in 0..BRANCHES {
        let a = 1 + rng.next_range(n - 1);
        let b = 1 + rng.next_range(n - 1);
        step_a[i] = a;
        step_b[i] = b;
        let ap = curve.smul(a, gen, &mut ops);
        let bq = curve.smul(b, target, &mut ops);
        step_pts[i] = curve.add(ap, bq, &mut ops);
    }

    let mut lanes = [FpPoint::Infinity; W];
    let mut la = [0u64; W];
    let mut lb = [0u64; W];
    for i in 0..W {
        let a = 1 + rng.next_range(n - 1);
        let b = 1 + rng.next_range(n - 1);
        la[i] = a;
        lb[i] = b;
        let ap = curve.smul(a, gen, &mut ops);
        let bq = curve.smul(b, target, &mut ops);
        lanes[i] = curve.add(ap, bq, &mut ops);
    }

    // Distinguished-point mask tuned to small-to-medium prime orders (12b..18b):
    // DP rate ~ 1/4 for 12b..14b, 1/8 for 16b..18b.
    let dp_mask: u64 = if n < 32_768 { 0x3 } else { 0x7 };
    let mut table: HashMap<(u64, u64), (u64, u64)> = HashMap::with_capacity(2048);
    let mut total_steps = 0u64;

    let max_rounds = (n as usize).max(2048) * 2;
    let mut denoms = Vec::with_capacity(W);
    let mut active_idx = Vec::with_capacity(W);
    let mut chosen_branch = [0usize; W];

    for _round in 0..max_rounds {
        denoms.clear();
        active_idx.clear();
        for i in 0..W {
            match lanes[i] {
                FpPoint::Infinity => {
                    let a = 1 + rng.next_range(n - 1);
                    let b = 1 + rng.next_range(n - 1);
                    la[i] = a;
                    lb[i] = b;
                    let ap = curve.smul(a, gen, &mut ops);
                    let bq = curve.smul(b, target, &mut ops);
                    lanes[i] = curve.add(ap, bq, &mut ops);
                }
                FpPoint::Affine { x, y } => {
                    if (x & dp_mask) == 0 {
                        if let Some(&(oa, ob)) = table.get(&(x, y)) {
                            let db = sub_mod_u64(ob, lb[i], n);
                            if db != 0 {
                                let da = sub_mod_u64(la[i], oa, n);
                                let inv_db = inv_mod_u64(db, n).expect("prime order N");
                                let sol = mul_mod_u64(da, inv_db, n);
                                return (sol, ops, total_steps);
                            }
                            // Cycle collision on same linear combination: reseed lane cleanly
                            let a = 1 + rng.next_range(n - 1);
                            let b = 1 + rng.next_range(n - 1);
                            la[i] = a;
                            lb[i] = b;
                            let ap = curve.smul(a, gen, &mut ops);
                            let bq = curve.smul(b, target, &mut ops);
                            lanes[i] = curve.add(ap, bq, &mut ops);
                            continue;
                        }
                        table.insert((x, y), (la[i], lb[i]));
                    }
                    let br = ((x ^ (x >> 4) ^ (y & 0xF)) as usize) & (BRANCHES - 1);
                    chosen_branch[i] = br;
                    if let FpPoint::Affine { x: sx, .. } = step_pts[br] {
                        if x != sx {
                            denoms.push(sub_mod_u64(sx, x, p));
                            active_idx.push(i);
                        } else {
                            lanes[i] = curve.add(lanes[i], step_pts[br], &mut ops);
                            la[i] = add_mod_u64(la[i], step_a[br], n);
                            lb[i] = add_mod_u64(lb[i], step_b[br], n);
                            total_steps += 1;
                        }
                    }
                }
            }
        }
        if !active_idx.is_empty() {
            let invs = batch_invert_mod_u64(&denoms, p, &mut ops).expect("distinct x");
            for (k, &i) in active_idx.iter().enumerate() {
                let br = chosen_branch[i];
                if let (
                    FpPoint::Affine { x: x1, y: y1 },
                    FpPoint::Affine { x: x2, y: y2 },
                ) = (lanes[i], step_pts[br])
                {
                    let num = sub_mod_u64(y2, y1, p);
                    let lam = mul_mod_u64(num, invs[k], p);
                    let lam2 = mul_mod_u64(lam, lam, p);
                    let x3 = sub_mod_u64(sub_mod_u64(lam2, x1, p), x2, p);
                    let y3 = sub_mod_u64(mul_mod_u64(lam, sub_mod_u64(x1, x3, p), p), y1, p);
                    ops.group_ops += 1;
                    ops.fp_sqr += 1;
                    ops.fp_mul += 2;
                    lanes[i] = FpPoint::Affine { x: x3, y: y3 };
                    la[i] = add_mod_u64(la[i], step_a[br], n);
                    lb[i] = add_mod_u64(lb[i], step_b[br], n);
                    total_steps += 1;
                }
            }
        }
    }
    panic!("Pollard rho exceeded bounded rounds without collision");
}
