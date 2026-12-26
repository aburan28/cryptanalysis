#![forbid(unsafe_code)]

//! Zero-dependency Monsky-Washnitzer p-adic cohomology (Kedlaya 2x2 Frobenius
//! matrix M_F mod p^3), exact Z/p^k Z Renes-Costello-Batina elliptic curve
//! arithmetic, p-adic Coleman integration, canonical N-torsion Teichmuller
//! lifting, and W=16 Pollard rho baseline.

use std::collections::HashMap;
use std::mem::size_of;

/// Deterministic SplitMix64 PRNG matching SEEDS.json (`splitmix64-v1`).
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

    pub fn gen_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        assert!(lo < hi_excl);
        let span = hi_excl - lo;
        let zone = u64::MAX - (u64::MAX % span);
        loop {
            let v = self.next_u64();
            if v < zone {
                return lo + (v % span);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Exact modular arithmetic over Z/mZ (u64 modulus, u128 intermediates)
// ---------------------------------------------------------------------------

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) + (b as u128)) % (m as u128)) as u64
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
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

#[inline]
pub fn mod_neg(a: u64, m: u64) -> u64 {
    let a = a % m;
    if a == 0 {
        0
    } else {
        m - a
    }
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

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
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

pub fn pow_u64(base: u64, exp: u32) -> u64 {
    let mut acc = 1u128;
    for _ in 0..exp {
        acc = acc
            .checked_mul(base as u128)
            .expect("pow_u64 u128 overflow");
    }
    u64::try_from(acc).expect("pow_u64 u64 overflow")
}

/// Deterministic Miller-Rabin primality test for all 64-bit unsigned integers.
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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    let witnesses: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    'outer: for &a in &witnesses {
        let a = a % n;
        if a == 0 {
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

/// Legendre symbol (a / p) for odd prime p.
pub fn legendre_symbol(a: u64, p: u64) -> i64 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root modulo an odd prime p.
pub fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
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
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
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

/// Hensel-lift y0 (with y0^2 == rhs mod p, y0 % p != 0) to y mod p^k.
pub fn hensel_sqrt_mod_pk(rhs: u64, y0: u64, p: u64, k: u32) -> u64 {
    assert!(!y0.is_multiple_of(p), "y0 must be a p-adic unit for Hensel lifting");
    let mut y = y0 % p;
    let mut cur_mod = p;
    for _ in 1..k {
        let next_mod = cur_mod * p;
        let y2 = mod_mul(y, y, next_mod);
        let diff = mod_sub(y2, rhs % next_mod, next_mod);
        assert_eq!(diff % cur_mod, 0);
        let inv2y = mod_inv(mod_mul(2, y, next_mod), next_mod)
            .expect("2y invertible mod p^k");
        let corr = mod_mul(diff, inv2y, next_mod);
        y = mod_sub(y, corr, next_mod);
        cur_mod = next_mod;
    }
    assert_eq!(mod_mul(y, y, cur_mod), rhs % cur_mod);
    y
}

/// Hensel-lift unit-root eigenvalue alpha of T^2 - t_e * T + p == 0 mod p^k
/// starting from alpha == t_e mod p (valid for ordinary curves p \nmid t_e).
pub fn unit_root_mod_pk(t_e: i64, p: u64, k: u32) -> u64 {
    let pk = pow_u64(p, k);
    let t_mod_pk = ((t_e as i128).rem_euclid(pk as i128)) as u64;
    let mut alpha = t_mod_pk % p;
    assert_ne!(alpha, 0, "supersingular curve has no unit root");
    let mut cur_mod = p;
    for _ in 1..k {
        let next_mod = cur_mod * p;
        let t_cur = t_mod_pk % next_mod;
        // f(alpha) = alpha^2 - t*alpha + p
        let f_val = mod_add(
            mod_sub(mod_mul(alpha, alpha, next_mod), mod_mul(t_cur, alpha, next_mod), next_mod),
            p % next_mod,
            next_mod,
        );
        // f'(alpha) = 2*alpha - t
        let fp_val = mod_sub(mod_mul(2, alpha, next_mod), t_cur, next_mod);
        let inv_fp = mod_inv(fp_val, next_mod).expect("2*alpha - t invertible for ordinary curve");
        alpha = mod_sub(alpha, mod_mul(f_val, inv_fp, next_mod), next_mod);
        cur_mod = next_mod;
    }
    let check = mod_add(
        mod_sub(mod_mul(alpha, alpha, pk), mod_mul(t_mod_pk, alpha, pk), pk),
        p % pk,
        pk,
    );
    assert_eq!(check, 0);
    assert_eq!(alpha % p, t_mod_pk % p);
    alpha
}

// ---------------------------------------------------------------------------
// Exact Elliptic Curve Arithmetic over F_p
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FpPoint {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
pub struct FpCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub trace: i64,
    pub generator: FpPoint,
}

impl FpCurve {
    pub fn is_nonsingular(p: u64, a: u64, b: u64) -> bool {
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p) != 0
    }

    pub fn is_on_curve(&self, pt: FpPoint) -> bool {
        match pt {
            FpPoint::Inf => true,
            FpPoint::Aff(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn add_raw(p: u64, a: u64, p1: FpPoint, p2: FpPoint) -> FpPoint {
        match (p1, p2) {
            (FpPoint::Inf, q) | (q, FpPoint::Inf) => q,
            (FpPoint::Aff(x1, y1), FpPoint::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return FpPoint::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), a, p);
                    let den = mod_mul(2, y1, p);
                    let inv = mod_inv(den, p).expect("2y invertible");
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(mod_mul(lam, lam, p), mod_mul(2, x1, p), p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    FpPoint::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = mod_inv(den, p).expect("dx invertible");
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    FpPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul_raw(p: u64, a: u64, mut base: FpPoint, mut k: u64) -> FpPoint {
        let mut acc = FpPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = Self::add_raw(p, a, acc, base);
            }
            base = Self::add_raw(p, a, base, base);
            k >>= 1;
        }
        acc
    }

    pub fn add(&self, p1: FpPoint, p2: FpPoint) -> FpPoint {
        Self::add_raw(self.p, self.a, p1, p2)
    }

    pub fn neg(&self, pt: FpPoint) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Aff(x, y) => FpPoint::Aff(x, mod_neg(y, self.p)),
        }
    }

    pub fn mul(&self, base: FpPoint, k: u64) -> FpPoint {
        Self::mul_raw(self.p, self.a, base, k)
    }

    /// Exact point count via Legendre symbol sum (fast for small p <= 4096).
    pub fn exact_order_legendre(p: u64, a: u64, b: u64) -> u64 {
        let mut sum: i64 = 0;
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
            sum += legendre_symbol(rhs, p);
        }
        (p as i64 + 1 + sum) as u64
    }

    /// Find a non-infinity affine point on y^2 = x^3 + ax + b over F_p.
    pub fn find_point(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> FpPoint {
        loop {
            let x = rng.gen_range(0, p);
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
            if rhs != 0 {
                if let Some(y) = sqrt_mod_p(rhs, p) {
                    if y != 0 {
                        return FpPoint::Aff(x, y);
                    }
                }
            }
        }
    }

    /// Shanks-Mestre BSGS exact order check for prime-order curves with p >= 100.
    /// Returns Some((order, generator)) iff #E(F_p) is prime and != p.
    pub fn check_ordinary_prime_order_bsgs(
        p: u64,
        a: u64,
        b: u64,
        rng: &mut SplitMix64,
    ) -> Option<(u64, FpPoint)> {
        if !Self::is_nonsingular(p, a, b) {
            return None;
        }
        if p <= 2000 {
            let n = Self::exact_order_legendre(p, a, b);
            if n == p || !is_prime_u64(n) {
                return None;
            }
            let g = Self::find_point(p, a, b, rng);
            assert_eq!(Self::mul_raw(p, a, g, n), FpPoint::Inf);
            return Some((n, g));
        }
        let g = Self::find_point(p, a, b, rng);
        let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
        let m = ((2.0 * (bound as f64)).sqrt().ceil() as u64).max(2);
        let mut table: HashMap<FpPoint, u64> = HashMap::with_capacity((m + 1) as usize);
        let mut cur = FpPoint::Inf;
        for j in 0..=m {
            table.entry(cur).or_insert(j);
            cur = Self::add_raw(p, a, cur, g);
        }
        let step_g = cur; // [m+1]? Wait: after m+1 steps cur = [m+1]g, let's compute exact [m]g
        let _ = step_g;
        let mg = Self::mul_raw(p, a, g, m);
        let neg_mg = match mg {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Aff(x, y) => FpPoint::Aff(x, mod_neg(y, p)),
        };
        let q = Self::mul_raw(p, a, g, p + 1);
        let max_i = (bound / m) + 2;
        let mut cand_pos = q;
        let mut cand_neg = q;
        let mut found_orders: Vec<u64> = Vec::new();
        for i in 0..=max_i {
            if let Some(&j) = table.get(&cand_pos) {
                // Q + i*m*G = j*G => (p + 1 + i*m - j)*G = O
                let ord = (p as i128 + 1 + (i as i128) * (m as i128) - (j as i128)) as i64;
                if ord > 0 && ((ord - (p as i64 + 1)).unsigned_abs() <= bound) {
                    found_orders.push(ord as u64);
                }
            }
            if i > 0 {
                if let Some(&j) = table.get(&cand_neg) {
                    // Q - i*m*G = j*G => (p + 1 - i*m - j)*G = O
                    let ord = (p as i128 + 1 - (i as i128) * (m as i128) - (j as i128)) as i64;
                    if ord > 0 && ((ord - (p as i64 + 1)).unsigned_abs() <= bound) {
                        found_orders.push(ord as u64);
                    }
                }
            }
            cand_pos = Self::add_raw(p, a, cand_pos, mg);
            cand_neg = Self::add_raw(p, a, cand_neg, neg_mg);
        }
        found_orders.sort_unstable();
        found_orders.dedup();
        if found_orders.len() != 1 {
            return None;
        }
        let n = found_orders[0];
        if n == p || !is_prime_u64(n) {
            return None;
        }
        // Double-check uniqueness in Hasse interval: 4*sqrt(p) < n guarantees #E = n.
        if (2 * bound) >= n {
            return None;
        }
        if Self::mul_raw(p, a, g, n) != FpPoint::Inf {
            return None;
        }
        Some((n, g))
    }

    /// Generate an ordinary prime-order curve over a specified prime p.
    pub fn generate_for_prime(p: u64, rng: &mut SplitMix64) -> Self {
        loop {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            if let Some((order, generator)) = Self::check_ordinary_prime_order_bsgs(p, a, b, rng) {
                let trace = (p as i64) + 1 - (order as i64);
                if trace != 0 && gcd_u64(order, p) == 1 {
                    return Self {
                        p,
                        a,
                        b,
                        order,
                        trace,
                        generator,
                    };
                }
            }
        }
    }

    /// Generate an ordinary prime-order curve with prime p of exact bit-length `bits`.
    pub fn generate_for_bits(bits: u32, rng: &mut SplitMix64) -> Self {
        let lo = ((1u64 << (bits - 1)) | 1).max(563);
        let hi = 1u64 << bits;
        loop {
            let p = rng.gen_range(lo, hi) | 1;
            if !is_prime_u64(p) || p < 11 {
                continue;
            }
            for _ in 0..8 {
                let a = rng.gen_range(1, p);
                let b = rng.gen_range(1, p);
                if let Some((order, generator)) = Self::check_ordinary_prime_order_bsgs(p, a, b, rng) {
                    let trace = (p as i64) + 1 - (order as i64);
                    if trace != 0 && gcd_u64(order, p) == 1 {
                        return Self {
                            p,
                            a,
                            b,
                            order,
                            trace,
                            generator,
                        };
                    }
                }
            }
        }
    }
}

/// Generate a verified anomalous curve (#E(F_p) = p) of exact bit-length `bits`
/// using class-number-1 CM discriminants D in {-11, -19, -43, -67, -163} with 4p = 1 + |D| v^2.
pub fn generate_anomalous_curve(bits: u32, idx: usize, rng: &mut SplitMix64) -> FpCurve {
    // (|D|, j-invariant) for class-number-1 CM orders with trace +/-1
    const CM_FAMILIES: [(u64, i128); 5] = [
        (11, -32_768),
        (19, -884_736),
        (43, -884_736_000),
        (67, -147_197_952_000),
        (163, -262_537_412_640_768_000),
    ];
    let lo_p = 1u64 << (bits - 1);
    let hi_p = 1u64 << bits;
    let start_fam = idx % CM_FAMILIES.len();
    for fam_off in 0..CM_FAMILIES.len() {
        let (d, j_val) = CM_FAMILIES[(start_fam + fam_off) % CM_FAMILIES.len()];
        let v_min = ((((4 * lo_p as u128).saturating_sub(1)) as f64 / d as f64).sqrt().ceil() as u64) | 1;
        let v_max = (((4 * hi_p as u128 - 1) as f64 / d as f64).sqrt().floor() as u64).max(v_min);
        if v_min > v_max {
            continue;
        }
        let mut candidates: Vec<u64> = Vec::new();
        let mut v = v_min;
        while v <= v_max {
            let num = 1u128 + (d as u128) * (v as u128) * (v as u128);
            if num.is_multiple_of(4) {
                let p = (num / 4) as u64;
                if p >= lo_p && p < hi_p && is_prime_u64(p) {
                    candidates.push(p);
                }
            }
            v += 2;
        }
        if candidates.is_empty() {
            continue;
        }
        let pick = candidates[(rng.next_u64() as usize) % candidates.len()];
        let p = pick;
        let j_mod = j_val.rem_euclid(p as i128) as u64;
        if j_mod == 0 || j_mod == 1728 % p {
            continue;
        }
        let den = mod_sub(1728 % p, j_mod, p);
        let Some(inv_den) = mod_inv(den, p) else {
            continue;
        };
        let k_j = mod_mul(j_mod, inv_den, p);
        let a0 = mod_mul(3, k_j, p);
        let b0 = mod_mul(2, k_j, p);
        // Find a QNR u to construct quadratic twist if needed
        let mut u = 2u64;
        while legendre_symbol(u, p) != -1 {
            u += 1;
        }
        let a1 = mod_mul(a0, mod_mul(u, u, p), p);
        let b1 = mod_mul(b0, mod_mul(mod_mul(u, u, p), u, p), p);
        for (a, b) in [(a0, b0), (a1, b1)] {
            if !FpCurve::is_nonsingular(p, a, b) {
                continue;
            }
            let g = FpCurve::find_point(p, a, b, rng);
            if FpCurve::mul_raw(p, a, g, p) == FpPoint::Inf {
                // Verify with a second random point to rule out triviality
                let g2 = FpCurve::find_point(p, a, b, rng);
                if FpCurve::mul_raw(p, a, g2, p) == FpPoint::Inf {
                    return FpCurve {
                        p,
                        a,
                        b,
                        order: p,
                        trace: 1,
                        generator: g,
                    };
                }
            }
        }
    }
    panic!("failed to construct anomalous curve for bits={bits}");
}

// ---------------------------------------------------------------------------
// Exact Complete Projective Elliptic Curve Arithmetic over Z/p^k Z (RCB 2016)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ProjPoint {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

#[derive(Clone, Debug)]
pub struct ZpkCurve {
    pub p: u64,
    pub k: u32,
    pub pk: u64,
    pub a: u64,
    pub b: u64,
    pub b3: u64,
}

impl ZpkCurve {
    pub fn new(p: u64, k: u32, a: u64, b: u64) -> Self {
        let pk = pow_u64(p, k);
        let a = a % pk;
        let b = b % pk;
        let b3 = mod_mul(3, b, pk);
        Self { p, k, pk, a, b, b3 }
    }

    pub fn infinity(&self) -> ProjPoint {
        ProjPoint { x: 0, y: 1, z: 0 }
    }

    pub fn is_on_curve(&self, pt: ProjPoint) -> bool {
        let m = self.pk;
        let y2z = mod_mul(mod_mul(pt.y, pt.y, m), pt.z, m);
        let x3 = mod_mul(mod_mul(pt.x, pt.x, m), pt.x, m);
        let z2 = mod_mul(pt.z, pt.z, m);
        let z3 = mod_mul(z2, pt.z, m);
        let rhs = mod_add(
            mod_add(x3, mod_mul(self.a, mod_mul(pt.x, z2, m), m), m),
            mod_mul(self.b, z3, m),
            m,
        );
        y2z == rhs
            && (!pt.x.is_multiple_of(self.p)
                || !pt.y.is_multiple_of(self.p)
                || !pt.z.is_multiple_of(self.p))
    }

    /// Renes-Costello-Batina (2016) Algorithm 1: complete projective addition
    /// over Z/p^k Z for odd-order short Weierstrass curves (zero exceptions).
    pub fn add(&self, p1: ProjPoint, p2: ProjPoint) -> ProjPoint {
        let m = self.pk;
        let t0 = mod_mul(p1.x, p2.x, m); // X1*X2
        let t1 = mod_mul(p1.y, p2.y, m); // Y1*Y2
        let t2 = mod_mul(p1.z, p2.z, m); // Z1*Z2
        let t3 = mod_sub(
            mod_mul(mod_add(p1.x, p1.y, m), mod_add(p2.x, p2.y, m), m),
            mod_add(t0, t1, m),
            m,
        ); // X1*Y2 + X2*Y1
        let t4 = mod_sub(
            mod_mul(mod_add(p1.x, p1.z, m), mod_add(p2.x, p2.z, m), m),
            mod_add(t0, t2, m),
            m,
        ); // X1*Z2 + X2*Z1
        let t5 = mod_sub(
            mod_mul(mod_add(p1.y, p1.z, m), mod_add(p2.y, p2.z, m), m),
            mod_add(t1, t2, m),
            m,
        ); // Y1*Z2 + Y2*Z1

        let a_t4 = mod_mul(self.a, t4, m);
        let b3_t2 = mod_mul(self.b3, t2, m);
        let a_t4_plus_b3_t2 = mod_add(a_t4, b3_t2, m);

        let w1 = mod_sub(t1, a_t4_plus_b3_t2, m); // Y1*Y2 - a*(X1*Z2+X2*Z1) - 3b*Z1*Z2
        let w2 = mod_add(t1, a_t4_plus_b3_t2, m); // Y1*Y2 + a*(X1*Z2+X2*Z1) + 3b*Z1*Z2

        let a_t0 = mod_mul(self.a, t0, m);
        let b3_t4 = mod_mul(self.b3, t4, m);
        let a2_t2 = mod_mul(mod_mul(self.a, self.a, m), t2, m);
        let w3 = mod_sub(mod_add(a_t0, b3_t4, m), a2_t2, m); // a*X1*X2 + 3b*(X1*Z2+X2*Z1) - a^2*Z1*Z2

        let w4 = mod_add(mod_mul(3, t0, m), mod_mul(self.a, t2, m), m); // 3*X1*X2 + a*Z1*Z2

        let x3 = mod_sub(mod_mul(t3, w1, m), mod_mul(t5, w3, m), m);
        let y3 = mod_add(mod_mul(w4, w3, m), mod_mul(w2, w1, m), m);
        let z3 = mod_add(mod_mul(t5, w2, m), mod_mul(t3, w4, m), m);

        debug_assert!(
            !x3.is_multiple_of(self.p) || !y3.is_multiple_of(self.p) || !z3.is_multiple_of(self.p)
        );
        ProjPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    pub fn neg(&self, pt: ProjPoint) -> ProjPoint {
        ProjPoint {
            x: pt.x,
            y: mod_neg(pt.y, self.pk),
            z: pt.z,
        }
    }

    pub fn sub(&self, p1: ProjPoint, p2: ProjPoint) -> ProjPoint {
        self.add(p1, self.neg(p2))
    }

    pub fn mul(&self, mut base: ProjPoint, mut k: u64) -> ProjPoint {
        let mut acc = self.infinity();
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn is_zero(&self, pt: ProjPoint) -> bool {
        pt.x.is_multiple_of(self.pk)
            && pt.z.is_multiple_of(self.pk)
            && !pt.y.is_multiple_of(self.p)
    }

    pub fn is_in_kernel_e1(&self, pt: ProjPoint) -> bool {
        pt.x.is_multiple_of(self.p) && pt.z.is_multiple_of(self.p) && !pt.y.is_multiple_of(self.p)
    }

    /// Normalize a projective point to canonical representative:
    /// - if Z is a p-adic unit, return (X/Z, Y/Z, 1)
    /// - otherwise (in E_1), Y is a p-adic unit, return (X/Y, 1, Z/Y)
    pub fn normalize(&self, pt: ProjPoint) -> ProjPoint {
        let m = self.pk;
        if !pt.z.is_multiple_of(self.p) {
            let inv_z = mod_inv(pt.z, m).expect("Z unit");
            ProjPoint {
                x: mod_mul(pt.x, inv_z, m),
                y: mod_mul(pt.y, inv_z, m),
                z: 1,
            }
        } else {
            let inv_y = mod_inv(pt.y, m).expect("Y unit in E_1");
            ProjPoint {
                x: mod_mul(pt.x, inv_y, m),
                y: 1,
                z: mod_mul(pt.z, inv_y, m),
            }
        }
    }

    pub fn eq_proj(&self, p1: ProjPoint, p2: ProjPoint) -> bool {
        self.normalize(p1) == self.normalize(p2)
    }

    /// Formal-group local parameter t = -X/Y mod p^k for a point in E_1(Z/p^k Z).
    /// Note: For short Weierstrass curves y^2 = x^3 + ax + b and p >= 5,
    /// log_{hat{E}}(t) = t + (2a/5) t^5 + O(t^7) == t mod p^k for k <= 3 (and k <= 4 for p >= 7).
    pub fn formal_group_log(&self, pt: ProjPoint) -> u64 {
        assert!(self.is_in_kernel_e1(pt), "point must lie in kernel E_1(Z/p^k Z)");
        let inv_y = mod_inv(pt.y, self.pk).expect("Y invertible in E_1");
        let t = mod_neg(mod_mul(pt.x, inv_y, self.pk), self.pk);
        assert_eq!(t % self.p, 0);
        t
    }

    /// Lift an affine F_p point (x0, y0) with chosen lifted x_tilde (x_tilde == x0 mod p).
    pub fn lift_point_with_x(&self, x_tilde: u64, y0: u64) -> ProjPoint {
        let m = self.pk;
        let x = x_tilde % m;
        let x2 = mod_mul(x, x, m);
        let rhs = mod_add(
            mod_add(mod_mul(x2, x, m), mod_mul(self.a, x, m), m),
            self.b,
            m,
        );
        let y = hensel_sqrt_mod_pk(rhs, y0, self.p, self.k);
        let pt = ProjPoint { x, y, z: 1 };
        debug_assert!(self.is_on_curve(pt));
        pt
    }

    /// Unique canonical N-torsion Teichmuller lift tau(P) in tilde{E}(Z/p^k Z)[N]
    /// for ordinary curves gcd(N, p) = 1: tau(P) = [p^{k-1} * (p^{-(k-1)} mod N)] tilde{P}.
    pub fn teichmuller_lift(&self, pt_fp: FpPoint, order_n: u64) -> ProjPoint {
        match pt_fp {
            FpPoint::Inf => self.infinity(),
            FpPoint::Aff(x0, y0) => {
                let tilde_p = self.lift_point_with_x(x0, y0);
                self.project_to_teichmuller(tilde_p, order_n)
            }
        }
    }

    pub fn project_to_teichmuller(&self, tilde_p: ProjPoint, order_n: u64) -> ProjPoint {
        let pk_minus_1 = pow_u64(self.p, self.k - 1);
        let inv_pk1_mod_n = mod_inv(pk_minus_1 % order_n, order_n)
            .expect("gcd(N, p) = 1 required for Teichmuller lift");
        let q = self.mul(tilde_p, pk_minus_1);
        self.mul(q, inv_pk1_mod_n)
    }

    /// Exact p-adic Coleman integral L(tilde{P}) = int_O^{tilde{P}} omega_0 mod p^k
    /// on ordinary curve (gcd(N, p) = 1): L(tilde{P}) = N^{-1} * log_{hat{E}}(t([N]tilde{P})) mod p^k.
    pub fn coleman_integral_ordinary(&self, tilde_p: ProjPoint, order_n: u64) -> u64 {
        let n_p = self.mul(tilde_p, order_n);
        let log_np = self.formal_group_log(n_p);
        let inv_n = mod_inv(order_n % self.pk, self.pk)
            .expect("N must be invertible mod p^k for ordinary curve");
        mod_mul(inv_n, log_np, self.pk)
    }

    /// Exact p-adic Coleman integral on anomalous curve (#E = p, k = 2):
    /// tilde{L}(P) = log_{hat{E}}(t([p]tilde{P})) in p*Z/p^2 Z.
    pub fn coleman_integral_anomalous(&self, pt_fp: FpPoint) -> u64 {
        match pt_fp {
            FpPoint::Inf => 0,
            FpPoint::Aff(x0, y0) => {
                let tilde_p = self.lift_point_with_x(x0, y0);
                let p_tilde_p = self.mul(tilde_p, self.p);
                self.formal_group_log(p_tilde_p)
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Panel 1A: Exact Zero-Dep Kedlaya 2x2 Monsky-Washnitzer Frobenius Matrix M_F
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct Poly {
    coeffs: Vec<u64>,
}

impl Poly {
    fn new(mut coeffs: Vec<u64>, m: u64) -> Self {
        for c in &mut coeffs {
            *c %= m;
        }
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    fn add(&self, other: &Self, m: u64) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *slot = mod_add(a, b, m);
        }
        Self::new(out, m)
    }

    fn sub(&self, other: &Self, m: u64) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *slot = mod_sub(a, b, m);
        }
        Self::new(out, m)
    }

    fn mul(&self, other: &Self, m: u64) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                out[i + j] = mod_add(out[i + j], mod_mul(a, b, m), m);
            }
        }
        Self::new(out, m)
    }

    fn scale(&self, c: u64, m: u64) -> Self {
        let out = self.coeffs.iter().map(|&x| mod_mul(x, c, m)).collect();
        Self::new(out, m)
    }

    fn pow(&self, mut exp: usize, m: u64) -> Self {
        let mut acc = Self::new(vec![1], m);
        let mut base = self.clone();
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc.mul(&base, m);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul(&base, m);
            }
        }
        acc
    }

    fn shift_x(&self, shift: usize, m: u64) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; shift + self.coeffs.len()];
        for (i, &c) in self.coeffs.iter().enumerate() {
            out[i + shift] = c % m;
        }
        Self::new(out, m)
    }

    fn deriv(&self, m: u64) -> Self {
        if self.coeffs.len() <= 1 {
            return Self::zero();
        }
        let mut out = vec![0u64; self.coeffs.len() - 1];
        for i in 1..self.coeffs.len() {
            out[i - 1] = mod_mul(self.coeffs[i], i as u64, m);
        }
        Self::new(out, m)
    }

    /// Exact division of `self` by monic cubic f(x) = x^3 + a*x + b over Z/mZ.
    fn div_rem_cubic(&self, a: u64, b: u64, m: u64) -> (Self, Self) {
        if self.coeffs.len() < 4 {
            return (Self::zero(), Self::new(self.coeffs.clone(), m));
        }
        let mut rem = self.coeffs.clone();
        let q_len = rem.len() - 3;
        let mut q = vec![0u64; q_len];
        for idx in (0..q_len).rev() {
            let lead = rem[idx + 3];
            q[idx] = lead;
            if lead != 0 {
                rem[idx + 3] = 0;
                rem[idx + 1] = mod_sub(rem[idx + 1], mod_mul(lead, a, m), m);
                rem[idx] = mod_sub(rem[idx], mod_mul(lead, b, m), m);
            }
        }
        rem.truncate(3);
        (Self::new(q, m), Self::new(rem, m))
    }

    fn reduce_mod(&self, new_m: u64) -> Self {
        Self::new(self.coeffs.clone(), new_m)
    }
}

#[derive(Clone, Debug)]
pub struct KedlayaMatrixResult {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub trace_exact: i64,
    pub m00: u64,
    pub m01: u64,
    pub m10: u64,
    pub m11: u64,
    pub trace_mod_p3: u64,
    pub expected_trace_mod_p3: u64,
    pub det_mod_p3: u64,
    pub unit_root_mod_p3: u64,
    pub trace_ok: bool,
    pub det_ok: bool,
    pub unit_root_ok: bool,
    pub cayley_hamilton_ok: bool,
    pub m4_term_vanishes_mod_p3: bool,
}

/// Divide a u64 coefficient by d = p^e * u (with gcd(u, p) = 1), asserting exact
/// divisibility by p^e and returning (val / p^e) * u^{-1} mod (m / p^e).
fn exact_div_odd(val: u64, denom: u64, p: u64, cur_m: u64) -> (u64, u32) {
    let mut d = denom;
    let mut e = 0u32;
    let mut v = val;
    let mut m = cur_m;
    while d.is_multiple_of(p) {
        assert_eq!(
            v % p,
            0,
            "Kedlaya exact divisibility violated: val={v}, denom={denom}, p={p}"
        );
        v /= p;
        d /= p;
        m /= p;
        e += 1;
    }
    let inv = mod_inv(d % m, m).expect("coprime part invertible");
    (mod_mul(v % m, inv, m), e)
}

/// Compute exact 2x2 Kedlaya / Monsky-Washnitzer Frobenius matrix M_F mod p^k
/// on H^1_{MW}(E) basis {omega_0 = dx/(2y), omega_1 = x dx/(2y)}.
/// Uses working precision p^{work_k} (e.g. work_k = 8 for k = 3, p <= 251)
/// and `num_terms` binomial terms (m = 0..num_terms-1).
pub fn kedlaya_frobenius_matrix(
    curve: &FpCurve,
    target_k: u32,
    work_k: u32,
    num_terms: usize,
) -> KedlayaMatrixResult {
    let p = curve.p;
    let pk = pow_u64(p, target_k);
    let m_init = pow_u64(p, work_k);
    let a = curve.a % m_init;
    let b = curve.b % m_init;

    // f(x) = x^3 + a*x + b
    let f_poly = Poly::new(vec![b, a, 0, 1], m_init);
    // f(x^p) = x^{3p} + a*x^p + b
    let mut f_xp_coeffs = vec![0u64; 3 * (p as usize) + 1];
    f_xp_coeffs[0] = b;
    f_xp_coeffs[p as usize] = a;
    f_xp_coeffs[3 * (p as usize)] = 1;
    let f_xp = Poly::new(f_xp_coeffs, m_init);
    // delta(x) = f(x^p) - f(x)^p (every coefficient divisible by p!)
    let f_p = f_poly.pow(p as usize, m_init);
    let delta = f_xp.sub(&f_p, m_init);
    for &c in &delta.coeffs {
        assert_eq!(c % p, 0, "f(x^p) - f(x)^p must vanish mod p");
    }

    // Precompute exact binomial coefficients binom(-1/2, m) mod m_init:
    // binom(-1/2, 0) = 1
    // binom(-1/2, m) = binom(-1/2, m-1) * (-(2m - 1)) / (2m)
    let mut binom = vec![1u64; num_terms];
    for m_idx in 1..num_terms {
        let num = mod_neg((2 * m_idx - 1) as u64, m_init);
        let den_inv = mod_inv((2 * m_idx) as u64, m_init)
            .expect("2*m invertible for odd prime p > 2*m");
        binom[m_idx] = mod_mul(binom[m_idx - 1], mod_mul(num, den_inv, m_init), m_init);
    }

    // Precompute powers delta^m mod m_init
    let mut delta_pows: Vec<Poly> = Vec::with_capacity(num_terms);
    delta_pows.push(Poly::new(vec![1], m_init));
    for m_idx in 1..num_terms {
        let next = delta_pows[m_idx - 1].mul(&delta, m_init);
        delta_pows.push(next);
    }

    // Columns of M_F: col[i] = (c0, c1) for sigma(omega_i) == c0*omega_0 + c1*omega_1 mod p^k
    let mut cols = [[0u64; 2]; 2];
    let mut m4_vanishes = true;

    for (basis_i, col_out) in cols.iter_mut().enumerate() {
        let mut acc0 = 0u64;
        let mut acc1 = 0u64;

        for (m_idx, delta_m) in delta_pows.iter().enumerate() {
            // Initial numerator polynomial: p * binom(-1/2, m) * x^{p*(i+1) - 1} * delta^m
            // Pole order: s_max = (p*(2*m + 1) - 1) / 2
            let shift = (p as usize) * (basis_i + 1) - 1;
            let coeff = mod_mul(p, binom[m_idx], m_init);
            let mut g = delta_m.scale(coeff, m_init).shift_x(shift, m_init);
            let s_max = ((p as usize) * (2 * m_idx + 1) - 1) / 2;

            let mut cur_prec = work_k;
            let mut cur_m = m_init;

            // Precompute Bezout v(x) = D^{-1} * (4a^2 - 9b*x + 6a*x^2) whenever cur_m changes
            let make_bezout = |m_now: u64| -> (u64, u64, Poly, Poly) {
                let a_now = a % m_now;
                let b_now = b % m_now;
                let d_val = mod_add(
                    mod_mul(4, mod_mul(mod_mul(a_now, a_now, m_now), a_now, m_now), m_now),
                    mod_mul(27, mod_mul(b_now, b_now, m_now), m_now),
                    m_now,
                );
                let inv_d = mod_inv(d_val, m_now).expect("discriminant unit mod p^M");
                let v0 = mod_mul(inv_d, mod_mul(4, mod_mul(a_now, a_now, m_now), m_now), m_now);
                let v1 = mod_mul(inv_d, mod_neg(mod_mul(9, b_now, m_now), m_now), m_now);
                let v2 = mod_mul(inv_d, mod_mul(6, a_now, m_now), m_now);
                let v_poly = Poly::new(vec![v0, v1, v2], m_now);
                let fp_poly = Poly::new(vec![a_now, 0, 3 % m_now], m_now);
                (a_now, b_now, v_poly, fp_poly)
            };

            let (mut a_now, mut b_now, mut v_poly, mut fp_poly) = make_bezout(cur_m);

            // Step 1: Exact pole reduction from s = s_max down to 1
            for s in (1..=s_max).rev() {
                let (q_poly, r_poly) = g.div_rem_cubic(a_now, b_now, cur_m);
                if r_poly.is_zero() {
                    g = q_poly;
                    continue;
                }
                // Write r = A_rem * f + B1 * f' with deg(B1) <= 2
                let rv = r_poly.mul(&v_poly, cur_m);
                let (_, b1) = rv.div_rem_cubic(a_now, b_now, cur_m);
                let b1_fp = b1.mul(&fp_poly, cur_m);
                let diff = r_poly.sub(&b1_fp, cur_m);
                let (a_rem, rem_chk) = diff.div_rem_cubic(a_now, b_now, cur_m);
                debug_assert!(rem_chk.is_zero(), "exact Bezout decomposition failed");

                // 2 * B1'(x) / (2s - 1)
                let two_b1p = b1.deriv(cur_m).scale(2, cur_m);
                let denom = (2 * s - 1) as u64;
                if denom.is_multiple_of(p) {
                    let mut loss = 0u32;
                    let mut d_tmp = denom;
                    while d_tmp.is_multiple_of(p) {
                        d_tmp /= p;
                        loss += 1;
                    }
                    assert!(cur_prec > loss, "working precision exhausted in pole reduction");
                    let new_prec = cur_prec - loss;
                    let new_m = pow_u64(p, new_prec);
                    let mut scaled_coeffs = Vec::with_capacity(two_b1p.coeffs.len());
                    for &c in &two_b1p.coeffs {
                        let (q_c, e_c) = exact_div_odd(c, denom, p, cur_m);
                        assert_eq!(e_c, loss);
                        scaled_coeffs.push(q_c);
                    }
                    let term = Poly::new(scaled_coeffs, new_m);
                    let q_plus_a = q_poly.add(&a_rem, cur_m).reduce_mod(new_m);
                    g = q_plus_a.add(&term, new_m);
                    cur_prec = new_prec;
                    cur_m = new_m;
                    let bz = make_bezout(cur_m);
                    a_now = bz.0;
                    b_now = bz.1;
                    v_poly = bz.2;
                    fp_poly = bz.3;
                } else {
                    let inv_d = mod_inv(denom % cur_m, cur_m).expect("2s-1 coprime to p");
                    let term = two_b1p.scale(inv_d, cur_m);
                    g = q_poly.add(&a_rem, cur_m).add(&term, cur_m);
                }
            }

            // Step 2: Horizontal Griffiths-Dwork degree reduction from deg(g) down to <= 1
            // (2j - 1) x^j dx/(2y) == -((2j - 3) A x^{j-2} + (2j - 4) B x^{j-3}) dx/(2y)
            let mut coeffs = g.coeffs;
            while coeffs.len() > 2 {
                let j = coeffs.len() - 1;
                let cj = coeffs.pop().unwrap_or(0) % cur_m;
                if cj == 0 {
                    continue;
                }
                let denom = (2 * j - 1) as u64;
                if denom.is_multiple_of(p) {
                    let (ratio, loss) = exact_div_odd(cj, denom, p, cur_m);
                    assert!(cur_prec > loss, "working precision exhausted in degree reduction");
                    let new_prec = cur_prec - loss;
                    let new_m = pow_u64(p, new_prec);
                    for slot in &mut coeffs {
                        *slot %= new_m;
                    }
                    cur_prec = new_prec;
                    cur_m = new_m;
                    a_now = a % cur_m;
                    b_now = b % cur_m;
                    let c_a = mod_mul(ratio, mod_mul((2 * j - 3) as u64, a_now, cur_m), cur_m);
                    coeffs[j - 2] = mod_sub(coeffs[j - 2], c_a, cur_m);
                    if j >= 3 {
                        let c_b = mod_mul(ratio, mod_mul((2 * j - 4) as u64, b_now, cur_m), cur_m);
                        coeffs[j - 3] = mod_sub(coeffs[j - 3], c_b, cur_m);
                    }
                } else {
                    let inv_d = mod_inv(denom % cur_m, cur_m).expect("2j-1 coprime to p");
                    let ratio = mod_mul(cj, inv_d, cur_m);
                    let c_a = mod_mul(ratio, mod_mul((2 * j - 3) as u64, a_now, cur_m), cur_m);
                    coeffs[j - 2] = mod_sub(coeffs[j - 2], c_a, cur_m);
                    if j >= 3 {
                        let c_b = mod_mul(ratio, mod_mul((2 * j - 4) as u64, b_now, cur_m), cur_m);
                        coeffs[j - 3] = mod_sub(coeffs[j - 3], c_b, cur_m);
                    }
                }
            }

            assert!(
                cur_prec >= target_k,
                "insufficient final precision: {cur_prec} < {target_k}"
            );
            let t0 = coeffs.first().copied().unwrap_or(0) % pk;
            let t1 = coeffs.get(1).copied().unwrap_or(0) % pk;
            if m_idx == num_terms - 1 && num_terms >= 5 && (t0 != 0 || t1 != 0) {
                m4_vanishes = false;
            }
            acc0 = mod_add(acc0, t0, pk);
            acc1 = mod_add(acc1, t1, pk);
        }

        col_out[0] = acc0;
        col_out[1] = acc1;
    }

    // M_F has columns = images of omega_0, omega_1:
    // M_F = [[cols[0][0], cols[1][0]], [cols[0][1], cols[1][1]]]
    let m00 = cols[0][0];
    let m10 = cols[0][1];
    let m01 = cols[1][0];
    let m11 = cols[1][1];

    let trace_mod_p3 = mod_add(m00, m11, pk);
    let expected_trace_mod_p3 = ((curve.trace as i128).rem_euclid(pk as i128)) as u64;
    let det_mod_p3 = mod_sub(mod_mul(m00, m11, pk), mod_mul(m01, m10, pk), pk);
    let trace_ok = trace_mod_p3 == expected_trace_mod_p3;
    let det_ok = det_mod_p3 == (p % pk);

    let unit_root = unit_root_mod_pk(curve.trace, p, target_k);
    let ur_eval = mod_add(
        mod_sub(
            mod_mul(unit_root, unit_root, pk),
            mod_mul(trace_mod_p3, unit_root, pk),
            pk,
        ),
        p % pk,
        pk,
    );
    let unit_root_ok = ur_eval == 0 && (unit_root % p == expected_trace_mod_p3 % p);

    // Check Cayley-Hamilton: M^2 - Tr(M)*M + det(M)*I == 0 mod p^3
    let sq00 = mod_add(mod_mul(m00, m00, pk), mod_mul(m01, m10, pk), pk);
    let sq01 = mod_add(mod_mul(m00, m01, pk), mod_mul(m01, m11, pk), pk);
    let sq10 = mod_add(mod_mul(m10, m00, pk), mod_mul(m11, m10, pk), pk);
    let sq11 = mod_add(mod_mul(m10, m01, pk), mod_mul(m11, m11, pk), pk);
    let ch00 = mod_add(mod_sub(sq00, mod_mul(trace_mod_p3, m00, pk), pk), det_mod_p3, pk);
    let ch01 = mod_sub(sq01, mod_mul(trace_mod_p3, m01, pk), pk);
    let ch10 = mod_sub(sq10, mod_mul(trace_mod_p3, m10, pk), pk);
    let ch11 = mod_add(mod_sub(sq11, mod_mul(trace_mod_p3, m11, pk), pk), det_mod_p3, pk);
    let cayley_hamilton_ok = ch00 == 0 && ch01 == 0 && ch10 == 0 && ch11 == 0;

    KedlayaMatrixResult {
        p,
        a: curve.a,
        b: curve.b,
        order: curve.order,
        trace_exact: curve.trace,
        m00,
        m01,
        m10,
        m11,
        trace_mod_p3,
        expected_trace_mod_p3,
        det_mod_p3,
        unit_root_mod_p3: unit_root,
        trace_ok,
        det_ok,
        unit_root_ok,
        cayley_hamilton_ok,
        m4_term_vanishes_mod_p3: m4_vanishes,
    }
}

// ---------------------------------------------------------------------------
// Panel 3: Cold W = 16 Pollard Rho Baseline (O(1) RAM)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct WalkStep {
    pt: FpPoint,
    da: u64,
    db: u64,
}

#[derive(Clone, Copy, Debug)]
struct WalkState {
    pt: FpPoint,
    a: u64,
    b: u64,
}

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u32,
    pub ram_bytes: usize,
}

pub fn pollard_rho_w16_ram_bytes() -> usize {
    16 * size_of::<WalkStep>() + 2 * size_of::<WalkState>()
}

pub fn pollard_rho_w16(
    curve: &FpCurve,
    q: FpPoint,
    rng: &mut SplitMix64,
) -> RhoSolveResult {
    let n = curve.order;
    let g = curve.generator;
    let ram_bytes = pollard_rho_w16_ram_bytes();
    let mut total_steps = 0u64;

    for restart in 0u32..32 {
        let mut table = [WalkStep {
            pt: FpPoint::Inf,
            da: 0,
            db: 0,
        }; 16];
        for slot in &mut table {
            let da = rng.gen_range(1, n);
            let db = rng.gen_range(1, n);
            let pt = curve.add(curve.mul(g, da), curve.mul(q, db));
            *slot = WalkStep { pt, da, db };
        }
        let step_fn = |st: WalkState| -> WalkState {
            let idx = match st.pt {
                FpPoint::Inf => 0usize,
                FpPoint::Aff(x, _) => (x & 15) as usize,
            };
            let w = table[idx];
            WalkState {
                pt: curve.add(st.pt, w.pt),
                a: mod_add(st.a, w.da, n),
                b: mod_add(st.b, w.db, n),
            }
        };

        let a0 = rng.gen_range(1, n);
        let b0 = rng.gen_range(1, n);
        let start = WalkState {
            pt: curve.add(curve.mul(g, a0), curve.mul(q, b0)),
            a: a0,
            b: b0,
        };
        let mut tort = start;
        let mut hare = start;

        loop {
            tort = step_fn(tort);
            hare = step_fn(step_fn(hare));
            total_steps += 3;
            if tort.pt == hare.pt {
                let db = mod_sub(hare.b, tort.b, n);
                if db != 0 {
                    if let Some(inv_db) = mod_inv(db, n) {
                        let da = mod_sub(tort.a, hare.a, n);
                        let k_rec = mod_mul(da, inv_db, n);
                        let verified = curve.mul(g, k_rec) == q;
                        if verified {
                            return RhoSolveResult {
                                recovered_k: k_rec,
                                verified: true,
                                steps: total_steps,
                                restarts: restart,
                                ram_bytes,
                            };
                        }
                    }
                }
                break;
            }
        }
    }
    RhoSolveResult {
        recovered_k: 0,
        verified: false,
        steps: total_steps,
        restarts: 32,
        ram_bytes,
    }
}

// ---------------------------------------------------------------------------
// Statistical Audit Helpers (6 Channels + OLS Regression)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SixChannelStats {
    pub n_points: usize,
    pub lsb_z: f64,
    pub msb_z: f64,
    pub half_z: f64,
    pub pearson_r: f64,
    pub pearson_z: f64,
    pub auc: f64,
    pub auc_z: f64,
    pub mi_raw_bits: f64,
    pub mi_bias_corrected_bits: f64,
    pub mi_z: f64,
    pub max_abs_z: f64,
}

fn two_sample_z(xs: &[f64], flags: &[bool]) -> f64 {
    let (mut n0, mut s0, mut ss0) = (0usize, 0.0, 0.0);
    let (mut n1, mut s1, mut ss1) = (0usize, 0.0, 0.0);
    for (&x, &f) in xs.iter().zip(flags.iter()) {
        if f {
            n1 += 1;
            s1 += x;
            ss1 += x * x;
        } else {
            n0 += 1;
            s0 += x;
            ss0 += x * x;
        }
    }
    if n0 < 2 || n1 < 2 {
        return 0.0;
    }
    let m0 = s0 / n0 as f64;
    let m1 = s1 / n1 as f64;
    let v0 = (ss0 / n0 as f64 - m0 * m0).max(1e-18);
    let v1 = (ss1 / n1 as f64 - m1 * m1).max(1e-18);
    let se = (v0 / n0 as f64 + v1 / n1 as f64).sqrt();
    (m1 - m0) / se
}

fn exact_roc_auc_and_z(scores: &[f64], labels: &[bool]) -> (f64, f64) {
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n_pos = pairs.iter().filter(|x| x.1).count() as f64;
    let n_neg = (pairs.len() as f64) - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return (0.5, 0.0);
    }
    // Average rank for ties
    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        let pos_in_group = pairs[i..j].iter().filter(|x| x.1).count() as f64;
        rank_sum_pos += pos_in_group * avg_rank;
        i = j;
    }
    let u = rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0;
    let auc = u / (n_pos * n_neg);
    let se = ((n_pos + n_neg + 1.0) / (12.0 * n_pos * n_neg)).sqrt();
    let z = (auc - 0.5) / se;
    (auc, z)
}

pub fn compute_six_channel_stats(
    l_norm: &[f64],
    k_norm: &[f64],
    lsb_flags: &[bool],
    msb_flags: &[bool],
    half_flags: &[bool],
    mi_bins: usize,
) -> SixChannelStats {
    let n = l_norm.len();
    assert_eq!(n, k_norm.len());
    let lsb_z = two_sample_z(l_norm, lsb_flags);
    let msb_z = two_sample_z(l_norm, msb_flags);
    let half_z = two_sample_z(l_norm, half_flags);

    // Pearson correlation r(L, k)
    let mean_l = l_norm.iter().sum::<f64>() / n as f64;
    let mean_k = k_norm.iter().sum::<f64>() / n as f64;
    let mut cov = 0.0;
    let mut vl = 0.0;
    let mut vk = 0.0;
    for (&l, &k) in l_norm.iter().zip(k_norm.iter()) {
        let dl = l - mean_l;
        let dk = k - mean_k;
        cov += dl * dk;
        vl += dl * dl;
        vk += dk * dk;
    }
    let pearson_r = if vl > 0.0 && vk > 0.0 {
        cov / (vl * vk).sqrt()
    } else {
        0.0
    };
    let pearson_z = pearson_r * ((n - 1) as f64).sqrt();

    let (auc, auc_z) = exact_roc_auc_and_z(l_norm, half_flags);

    // Binned mutual information (mi_bins x mi_bins)
    let mut counts = vec![0usize; mi_bins * mi_bins];
    let mut cx = vec![0usize; mi_bins];
    let mut cy = vec![0usize; mi_bins];
    for (&l, &k) in l_norm.iter().zip(k_norm.iter()) {
        let bx = ((l * mi_bins as f64).floor() as usize).min(mi_bins - 1);
        let by = ((k * mi_bins as f64).floor() as usize).min(mi_bins - 1);
        counts[bx * mi_bins + by] += 1;
        cx[bx] += 1;
        cy[by] += 1;
    }
    let nf = n as f64;
    let mut mi_nats = 0.0;
    for bx in 0..mi_bins {
        if cx[bx] == 0 {
            continue;
        }
        let px = cx[bx] as f64 / nf;
        for by in 0..mi_bins {
            let c = counts[bx * mi_bins + by];
            if c == 0 {
                continue;
            }
            let py = cy[by] as f64 / nf;
            let pxy = c as f64 / nf;
            mi_nats += pxy * (pxy / (px * py)).ln();
        }
    }
    let ln2 = std::f64::consts::LN_2;
    let mi_raw_bits = mi_nats / ln2;
    let df = ((mi_bins - 1) * (mi_bins - 1)) as f64;
    let mm_bias_bits = df / (2.0 * nf * ln2);
    let mi_bias_corrected_bits = (mi_raw_bits - mm_bias_bits).max(0.0);
    // G-test statistic G = 2 * n * MI_nats ~ chi^2(df); standardized Z = (G - df)/sqrt(2*df)
    let g_stat = 2.0 * nf * mi_nats;
    let mi_z = (g_stat - df) / (2.0 * df).sqrt();

    let max_abs_z = [lsb_z, msb_z, half_z, pearson_z, auc_z, mi_z]
        .iter()
        .map(|z| z.abs())
        .fold(0.0f64, f64::max);

    SixChannelStats {
        n_points: n,
        lsb_z,
        msb_z,
        half_z,
        pearson_r,
        pearson_z,
        auc,
        auc_z,
        mi_raw_bits,
        mi_bias_corrected_bits,
        mi_z,
        max_abs_z,
    }
}

/// Ordinary least squares slope, intercept, and 95% CI half-width for (x_i, y_i).
pub fn ols_slope_ci95(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        sxx += (x - mx) * (x - mx);
        sxy += (x - mx) * (y - my);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut rss = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (intercept + slope * x);
        rss += r * r;
    }
    let se_slope = (rss / ((n - 2.0).max(1.0) * sxx)).sqrt();
    let ci95 = 1.96 * se_slope;
    (slope, intercept, ci95)
}

// ---------------------------------------------------------------------------
// Minimal Zero-Dep JSON Loader for SEEDS.json
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub study_id: String,
    pub master_seed: u64,
    pub stream_p1a_curves: u64,
    pub stream_p1b_curves: u64,
    pub stream_p1b_targets: u64,
    pub stream_p2_curves: u64,
    pub stream_p2_pairs: u64,
    pub stream_p2_points: u64,
    pub stream_p3_curves: u64,
    pub stream_p3_targets: u64,
    pub stream_p3_walks: u64,
    pub panel1a_primes: Vec<u64>,
    pub panel1a_k: u32,
    pub panel1a_work_k: u32,
    pub panel1a_terms: usize,
    pub panel1b_bits: Vec<u32>,
    pub panel1b_k: u32,
    pub panel1b_add_pairs: usize,
    pub panel1b_targets: usize,
    pub panel2_bits: Vec<u32>,
    pub panel2_k: u32,
    pub panel2_hom_pairs: usize,
    pub panel2_points: usize,
    pub panel2_mi_bins: usize,
    pub panel3_bits: Vec<u32>,
    pub panel3_targets: usize,
}

fn extract_u64(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("invalid u64")
}

fn extract_string(json: &str, key: &str) -> String {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    assert!(after.starts_with('"'));
    let inner = &after[1..];
    let end = inner.find('"').expect("unterminated string");
    inner[..end].to_string()
}

fn extract_u64_array(json: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    let body = &rest[lb + 1..lb + rb];
    body.split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("invalid array u64"))
        .collect()
}

impl SeedsConfig {
    pub fn parse(json: &str) -> Self {
        Self {
            study_id: extract_string(json, "study_id"),
            master_seed: extract_u64(json, "master_seed"),
            stream_p1a_curves: extract_u64(json, "panel1a_kedlaya_curves"),
            stream_p1b_curves: extract_u64(json, "panel1b_anomalous_curves"),
            stream_p1b_targets: extract_u64(json, "panel1b_anomalous_targets"),
            stream_p2_curves: extract_u64(json, "panel2_ordinary_curves"),
            stream_p2_pairs: extract_u64(json, "panel2_teichmuller_pairs"),
            stream_p2_points: extract_u64(json, "panel2_perturbation_points"),
            stream_p3_curves: extract_u64(json, "panel3_rho_curves"),
            stream_p3_targets: extract_u64(json, "panel3_rho_targets"),
            stream_p3_walks: extract_u64(json, "panel3_rho_walks"),
            panel1a_primes: extract_u64_array(json, "panel1a_primes"),
            panel1a_k: extract_u64(json, "k_precision") as u32,
            panel1a_work_k: extract_u64(json, "work_precision") as u32,
            panel1a_terms: extract_u64(json, "binomial_terms") as usize,
            panel1b_bits: extract_u64_array(json, "panel1b_anomalous_bits")
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            panel1b_k: 2,
            panel1b_add_pairs: extract_u64(json, "additivity_pairs_per_curve") as usize,
            panel1b_targets: extract_u64(json, "targets_per_curve") as usize,
            panel2_bits: extract_u64_array(json, "panel2_curve_bits")
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            panel2_k: 3,
            panel2_hom_pairs: extract_u64(json, "hom_pairs_per_curve") as usize,
            panel2_points: extract_u64(json, "points_per_curve_recipe") as usize,
            panel2_mi_bins: extract_u64(json, "mi_bins") as usize,
            panel3_bits: extract_u64_array(json, "panel3_curve_bits")
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            panel3_targets: 4,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_kedlaya_frobenius_matrix_small_and_251() {
        let mut rng = SplitMix64::new(42);
        for &p in &[11u64, 29, 71, 131, 251] {
            let curve = FpCurve::generate_for_prime(p, &mut rng);
            let res = kedlaya_frobenius_matrix(&curve, 3, 8, 5);
            assert!(res.trace_ok, "trace mismatch at p={p}: {res:?}");
            assert!(res.det_ok, "det mismatch at p={p}: {res:?}");
            assert!(res.unit_root_ok, "unit root mismatch at p={p}: {res:?}");
            assert!(res.cayley_hamilton_ok, "CH mismatch at p={p}: {res:?}");
            assert!(res.m4_term_vanishes_mod_p3, "m=4 term non-zero mod p^3 at p={p}");
        }
    }

    #[test]
    fn test_anomalous_coleman_o1_solver() {
        let mut rng = SplitMix64::new(77);
        for (idx, &bits) in [10u32, 13, 16].iter().enumerate() {
            let curve = generate_anomalous_curve(bits, idx, &mut rng);
            assert_eq!(curve.order, curve.p);
            let mut zpk = ZpkCurve::new(curve.p, 2, curve.a, curve.b);
            if zpk.coleman_integral_anomalous(curve.generator) == 0 {
                zpk = ZpkCurve::new(curve.p, 2, curve.a + curve.p, curve.b);
            }
            let lg = zpk.coleman_integral_anomalous(curve.generator);
            assert_ne!(lg, 0);
            assert_eq!(lg % curve.p, 0);
            let k_secret = rng.gen_range(2, curve.p - 1);
            let q = curve.mul(curve.generator, k_secret);
            let lq = zpk.coleman_integral_anomalous(q);
            let inv_lg = mod_inv(lg / curve.p, curve.p).unwrap();
            let k_rec = mod_mul(lq / curve.p, inv_lg, curve.p);
            assert_eq!(k_rec, k_secret);
            assert_eq!(curve.mul(curve.generator, k_rec), q);
        }
    }

    #[test]
    fn test_coleman_torsion_annihilation_and_perturbation_only() {
        let mut rng = SplitMix64::new(99);
        let curve = FpCurve::generate_for_bits(12, &mut rng);
        let zpk = ZpkCurve::new(curve.p, 3, curve.a, curve.b);
        for _ in 0..16 {
            let k = rng.gen_range(1, curve.order);
            let pt = curve.mul(curve.generator, k);
            let FpPoint::Aff(x0, y0) = pt else { continue };
            let tau = zpk.teichmuller_lift(pt, curve.order);
            assert!(zpk.is_zero(zpk.mul(tau, curve.order)));
            assert_eq!(zpk.coleman_integral_ordinary(tau, curve.order), 0);

            // Perturbed lift
            let off = rng.gen_range(1, curve.p * curve.p);
            let x_tilde = mod_add(x0, mod_mul(off, curve.p, zpk.pk), zpk.pk);
            let tilde_p = zpk.lift_point_with_x(x_tilde, y0);
            let e_p = zpk.sub(tilde_p, tau);
            assert!(zpk.is_in_kernel_e1(e_p));
            let l_tilde = zpk.coleman_integral_ordinary(tilde_p, curve.order);
            let l_e = zpk.formal_group_log(e_p);
            assert_eq!(l_tilde, l_e);
        }
    }

    #[test]
    fn test_pollard_rho_w16_solves() {
        let mut rng = SplitMix64::new(123);
        let curve = FpCurve::generate_for_bits(14, &mut rng);
        let k = rng.gen_range(2, curve.order - 1);
        let q = curve.mul(curve.generator, k);
        let res = pollard_rho_w16(&curve, q, &mut rng);
        assert!(res.verified);
        assert_eq!(res.recovered_k, k);
        assert!(res.ram_bytes <= 1024);
    }
}
