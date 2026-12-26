#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::f64::consts::{E, PI};
use std::time::Instant;

/// Deterministic SplitMix64 PRNG (matching `splitmix64-v1` in SEEDS.json).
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

/// Exact field-operation counter (`ops30 = fmul + 30 * finv`).
#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl OpCounter {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= m as u128 {
        (s - m as u128) as u64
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
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

#[inline]
pub fn mod_mul_c(a: u64, b: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.fmul += 1;
    mod_mul(a, b, m)
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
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

pub fn mod_pow_c(mut base: u64, mut exp: u64, m: u64, ops: &mut OpCounter) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul_c(acc, base, m, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = mod_mul_c(base, base, m, ops);
        }
    }
    acc
}

/// Exact modular inverse via iterative extended Euclidean algorithm.
pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if m <= 1 || a == 0 {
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

#[inline]
pub fn mod_inv_c(a: u64, m: u64, ops: &mut OpCounter) -> Option<u64> {
    ops.finv += 1;
    mod_inv(a, m)
}

/// Deterministic Miller-Rabin primality test exact for all 64-bit integers.
pub fn is_prime(n: u64) -> bool {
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

/// Tonelli-Shanks modular square root mod odd prime `p`.
pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let mut ops = OpCounter::new();
    tonelli_shanks_c(n, p, &mut ops)
}

pub fn tonelli_shanks_c(n: u64, p: u64, ops: &mut OpCounter) -> Option<u64> {
    let a = n % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if mod_pow_c(a, (p - 1) / 2, p, ops) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow_c(a, (p + 1) / 4, p, ops));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow_c(z, (p - 1) / 2, p, ops) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow_c(z, q, p, ops);
    let mut t = mod_pow_c(a, q, p, ops);
    let mut r = mod_pow_c(a, q.div_ceil(2), p, ops);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mod_mul_c(t, t, p, ops);
        while t2 != 1 {
            t2 = mod_mul_c(t2, t2, p, ops);
            i += 1;
            if i >= m {
                return None;
            }
        }
        let b = mod_pow_c(c, 1u64 << (m - i - 1), p, ops);
        m = i;
        c = mod_mul_c(b, b, p, ops);
        t = mod_mul_c(t, c, p, ops);
        r = mod_mul_c(r, b, p, ops);
    }
    Some(r)
}

/// Short-Weierstrass prime-order elliptic curve E: y^2 = x^3 + a*x + b (mod p).
#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub gx: u64,
    pub gy: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Infinity,
    Affine(u64, u64),
}

impl Curve {
    pub fn generator(&self) -> EcPoint {
        EcPoint::Affine(self.gx, self.gy)
    }

    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Infinity => true,
            EcPoint::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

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

    pub fn double(&self, pt: EcPoint) -> EcPoint {
        let mut ops = OpCounter::new();
        self.double_c(pt, &mut ops)
    }

    pub fn double_c(&self, pt: EcPoint, ops: &mut OpCounter) -> EcPoint {
        match pt {
            EcPoint::Infinity => EcPoint::Infinity,
            EcPoint::Affine(x, y) => {
                if y == 0 {
                    return EcPoint::Infinity;
                }
                let x2 = mod_mul_c(x, x, self.p, ops);
                let num = mod_add(mod_mul_c(3, x2, self.p, ops), self.a, self.p);
                let den = mod_add(y, y, self.p);
                let inv = match mod_inv_c(den, self.p, ops) {
                    Some(v) => v,
                    None => return EcPoint::Infinity,
                };
                let lam = mod_mul_c(num, inv, self.p, ops);
                let lam2 = mod_mul_c(lam, lam, self.p, ops);
                let x3 = mod_sub(mod_sub(lam2, x, self.p), x, self.p);
                let y3 = mod_sub(mod_mul_c(lam, mod_sub(x, x3, self.p), self.p, ops), y, self.p);
                EcPoint::Affine(x3, y3)
            }
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        let mut ops = OpCounter::new();
        self.add_c(p1, p2, &mut ops)
    }

    pub fn add_c(&self, p1: EcPoint, p2: EcPoint, ops: &mut OpCounter) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Infinity, q) => q,
            (p, EcPoint::Infinity) => p,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double_c(p1, ops);
                    }
                    return EcPoint::Infinity;
                }
                let dx = mod_sub(x2, x1, self.p);
                let dy = mod_sub(y2, y1, self.p);
                let inv = match mod_inv_c(dx, self.p, ops) {
                    Some(v) => v,
                    None => return EcPoint::Infinity,
                };
                let lam = mod_mul_c(dy, inv, self.p, ops);
                let lam2 = mod_mul_c(lam, lam, self.p, ops);
                let x3 = mod_sub(mod_sub(lam2, x1, self.p), x2, self.p);
                let y3 = mod_sub(mod_mul_c(lam, mod_sub(x1, x3, self.p), self.p, ops), y1, self.p);
                EcPoint::Affine(x3, y3)
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: EcPoint) -> EcPoint {
        let mut acc = EcPoint::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base);
            }
        }
        acc
    }

    pub fn verify_dlog(&self, k: u64, q: EcPoint) -> bool {
        if k == 0 || k >= self.n {
            return false;
        }
        self.scalar_mul(k, self.generator()) == q
    }
}

/// Find the exact group order of a point `g` inside the Hasse interval via BSGS,
/// returning `Some(order)` when `order` is prime, non-anomalous, and in Hasse bounds.
fn find_prime_order_hasse(curve: &Curve, g: EcPoint) -> Option<u64> {
    let p = curve.p;
    let h = (2.0 * (p as f64).sqrt()).floor() as u64 + 2;
    let m = (((2 * h) as f64).sqrt().ceil() as u64).max(2);

    // Baby steps: x([j]G) -> j for j = 0..=m
    let mut baby: HashMap<u64, u64> = HashMap::with_capacity((m + 2) as usize);
    let mut cur = EcPoint::Infinity;
    for j in 0..=m {
        if let EcPoint::Affine(x, _) = cur {
            baby.entry(x).or_insert(j);
        }
        cur = curve.add(cur, g);
    }

    let step = curve.scalar_mul(2 * m, g);
    let neg_step = curve.neg(step);
    let q0 = curve.scalar_mul(p + 1, g);

    let max_i = h / (2 * m) + 2;
    let mut gp_pos = q0;
    let mut gp_neg = q0;

    let check_candidate = |cand: u64| -> Option<u64> {
        if cand <= 4 || cand == p || !is_prime(cand) {
            return None;
        }
        let lo = (p + 1).saturating_sub(h);
        let hi = p + 1 + h;
        if cand < lo || cand > hi {
            return None;
        }
        if curve.scalar_mul(cand, g) == EcPoint::Infinity {
            Some(cand)
        } else {
            None
        }
    };

    for i in 0..=max_i {
        // Check Q0 + i*(2m)G = ±j G  => (p + 1 + i*2m ± j) G = O
        if gp_pos == EcPoint::Infinity {
            if let Some(ord) = check_candidate(p + 1 + i * 2 * m) {
                return Some(ord);
            }
        } else if let EcPoint::Affine(x, _) = gp_pos {
            if let Some(&j) = baby.get(&x) {
                let base = p + 1 + i * 2 * m;
                if let Some(ord) = check_candidate(base + j) {
                    return Some(ord);
                }
                if base > j {
                    if let Some(ord) = check_candidate(base - j) {
                        return Some(ord);
                    }
                }
            }
        }
        if i > 0 {
            if gp_neg == EcPoint::Infinity {
                if p + 1 > i * 2 * m {
                    if let Some(ord) = check_candidate(p + 1 - i * 2 * m) {
                        return Some(ord);
                    }
                }
            } else if let EcPoint::Affine(x, _) = gp_neg {
                if let Some(&j) = baby.get(&x) {
                    let base = (p + 1).saturating_sub(i * 2 * m);
                    if let Some(ord) = check_candidate(base + j) {
                        return Some(ord);
                    }
                    if base > j {
                        if let Some(ord) = check_candidate(base - j) {
                            return Some(ord);
                        }
                    }
                }
            }
        }
        gp_pos = curve.add(gp_pos, step);
        gp_neg = curve.add(gp_neg, neg_step);
    }
    None
}

/// Deterministically sample a non-anomalous, non-special-j prime-order curve E(F_p)
/// of exact prime bit-length `bits`.
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    assert!((10..=40).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let mut p = rng.gen_range(lo, hi) | 1;
        while p < hi && !is_prime(p) {
            p += 2;
        }
        if p >= hi || !is_prime(p) {
            continue;
        }
        for _ in 0..48 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            // Find a point on E(F_p)
            let mut g_opt = None;
            for _ in 0..24 {
                let x = rng.gen_range(1, p);
                let rhs = mod_add(
                    mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(a, x, p), p),
                    b,
                    p,
                );
                if let Some(y) = tonelli_shanks(rhs, p) {
                    if y != 0 {
                        g_opt = Some(EcPoint::Affine(x, y));
                        break;
                    }
                }
            }
            let g = match g_opt {
                Some(pt) => pt,
                None => continue,
            };
            let (gx, gy) = match g {
                EcPoint::Affine(x, y) => (x, y),
                EcPoint::Infinity => continue,
            };
            let trial = Curve {
                bits,
                p,
                a,
                b,
                n: 0,
                gx,
                gy,
            };
            if let Some(n) = find_prime_order_hasse(&trial, g) {
                // Ensure N itself also has exact or near bit-length and 2*N > p + 1 + 2*sqrt(p)
                let h = (2.0 * (p as f64).sqrt()).floor() as u64 + 2;
                if 2 * n > p + 1 + h {
                    let c = Curve { n, ..trial };
                    debug_assert!(c.is_on_curve(g));
                    debug_assert_eq!(c.scalar_mul(n, g), EcPoint::Infinity);
                    return c;
                }
            }
        }
    }
}

// =============================================================================
// PANEL 1A: ECDSA Signing, Verification, & Linear-Recurrence O(1) Recovery
// =============================================================================

#[derive(Clone, Copy, Debug)]
pub struct EcdsaSig {
    pub z: u64,
    pub r: u64,
    pub s: u64,
}

pub fn ecdsa_sign(curve: &Curve, d: u64, z: u64, k: u64) -> Option<EcdsaSig> {
    if k == 0 || k >= curve.n {
        return None;
    }
    let pt = curve.scalar_mul(k, curve.generator());
    let rx = match pt {
        EcPoint::Affine(x, _) => x % curve.n,
        EcPoint::Infinity => return None,
    };
    if rx == 0 {
        return None;
    }
    let kinv = mod_inv(k, curve.n)?;
    let num = mod_add(z % curve.n, mod_mul(rx, d % curve.n, curve.n), curve.n);
    let s = mod_mul(kinv, num, curve.n);
    if s == 0 {
        return None;
    }
    Some(EcdsaSig {
        z: z % curve.n,
        r: rx,
        s,
    })
}

pub fn ecdsa_verify(curve: &Curve, q: EcPoint, sig: EcdsaSig) -> bool {
    if sig.r == 0 || sig.r >= curve.n || sig.s == 0 || sig.s >= curve.n {
        return false;
    }
    let sinv = match mod_inv(sig.s, curve.n) {
        Some(v) => v,
        None => return false,
    };
    let u1 = mod_mul(sig.z, sinv, curve.n);
    let u2 = mod_mul(sig.r, sinv, curve.n);
    let p1 = curve.scalar_mul(u1, curve.generator());
    let p2 = curve.scalar_mul(u2, q);
    match curve.add(p1, p2) {
        EcPoint::Affine(x, _) => (x % curve.n) == sig.r,
        EcPoint::Infinity => false,
    }
}

/// Known-(a, b) 2-signature O(1) linear-recurrence ECDSA key recovery:
/// k1 = a*k0 + b (mod N) => d = (a*s1*z0 - s0*z1 + b*s0*s1) * (s0*r1 - a*s1*r0)^(-1) mod N.
pub fn recover_ecdsa_recurrence_known_ab(
    n: u64,
    sig0: EcdsaSig,
    sig1: EcdsaSig,
    a: u64,
    b: u64,
    ops: &mut OpCounter,
) -> Option<u64> {
    let as1 = mod_mul_c(a, sig1.s, n, ops);
    let t1 = mod_mul_c(as1, sig0.z, n, ops);
    let t2 = mod_mul_c(sig0.s, sig1.z, n, ops);
    let s0s1 = mod_mul_c(sig0.s, sig1.s, n, ops);
    let t3 = mod_mul_c(b, s0s1, n, ops);
    let num = mod_add(mod_sub(t1, t2, n), t3, n);

    let d1 = mod_mul_c(sig0.s, sig1.r, n, ops);
    let d2 = mod_mul_c(as1, sig0.r, n, ops);
    let den = mod_sub(d1, d2, n);
    let den_inv = mod_inv_c(den, n, ops)?;
    Some(mod_mul_c(num, den_inv, n, ops))
}

/// Unknown-(a, b) 4-signature exact algebraic elimination for ECDSA with k_{i+1} = a*k_i + b (mod N).
/// Eliminating b gives Δk_1 = a Δk_0, Δk_2 = a Δk_1; eliminating a gives Δk_0 Δk_2 - Δk_1^2 = 0,
/// a univariate quadratic C2*d^2 + C1*d + C0 = 0 (mod N) solved via Tonelli-Shanks.
pub fn recover_ecdsa_recurrence_unknown_ab(
    curve: &Curve,
    q: EcPoint,
    sigs: &[EcdsaSig; 4],
    ops: &mut OpCounter,
) -> Option<(u64, u64, u64)> {
    let n = curve.n;
    let mut u = [0u64; 4];
    let mut v = [0u64; 4];
    for i in 0..4 {
        let sinv = mod_inv_c(sigs[i].s, n, ops)?;
        u[i] = mod_mul_c(sigs[i].z, sinv, n, ops);
        v[i] = mod_mul_c(sigs[i].r, sinv, n, ops);
    }
    let mut alpha = [0u64; 3];
    let mut beta = [0u64; 3];
    for i in 0..3 {
        alpha[i] = mod_sub(u[i + 1], u[i], n);
        beta[i] = mod_sub(v[i + 1], v[i], n);
    }

    let c2 = mod_sub(
        mod_mul_c(beta[0], beta[2], n, ops),
        mod_mul_c(beta[1], beta[1], n, ops),
        n,
    );
    let t1 = mod_mul_c(alpha[0], beta[2], n, ops);
    let t2 = mod_mul_c(alpha[2], beta[0], n, ops);
    let t3 = mod_mul_c(alpha[1], beta[1], n, ops);
    let c1 = mod_sub(mod_add(t1, t2, n), mod_add(t3, t3, n), n);
    let c0 = mod_sub(
        mod_mul_c(alpha[0], alpha[2], n, ops),
        mod_mul_c(alpha[1], alpha[1], n, ops),
        n,
    );

    let mut candidates = Vec::with_capacity(2);
    if c2 == 0 {
        if c1 == 0 {
            return None;
        }
        let inv_c1 = mod_inv_c(c1, n, ops)?;
        let d = mod_mul_c(mod_sub(0, c0, n), inv_c1, n, ops);
        candidates.push(d);
    } else {
        let disc = mod_sub(
            mod_mul_c(c1, c1, n, ops),
            mod_mul_c(4 % n, mod_mul_c(c2, c0, n, ops), n, ops),
            n,
        );
        let root = tonelli_shanks_c(disc, n, ops)?;
        let inv_2c2 = mod_inv_c(mod_add(c2, c2, n), n, ops)?;
        let neg_c1 = mod_sub(0, c1, n);
        let d1 = mod_mul_c(mod_add(neg_c1, root, n), inv_2c2, n, ops);
        let d2 = mod_mul_c(mod_sub(neg_c1, root, n), inv_2c2, n, ops);
        candidates.push(d1);
        if d2 != d1 {
            candidates.push(d2);
        }
    }

    for d in candidates {
        if curve.verify_dlog(d, q) {
            let dk0 = mod_add(alpha[0], mod_mul_c(beta[0], d, n, ops), n);
            let dk1 = mod_add(alpha[1], mod_mul_c(beta[1], d, n, ops), n);
            let a_rec = if let Some(inv_dk0) = mod_inv_c(dk0, n, ops) {
                mod_mul_c(dk1, inv_dk0, n, ops)
            } else {
                0
            };
            let k0 = mod_add(u[0], mod_mul_c(v[0], d, n, ops), n);
            let k1 = mod_add(u[1], mod_mul_c(v[1], d, n, ops), n);
            let b_rec = mod_sub(k1, mod_mul_c(a_rec, k0, n, ops), n);
            return Some((d, a_rec, b_rec));
        }
    }
    None
}

// =============================================================================
// PANEL 1B & 2A: Zero-Dep Exact-Row-Op LLL + Babai Nearest-Plane CVP for HNP
// =============================================================================

#[derive(Clone, Debug)]
pub struct GramSchmidt {
    pub b_star: Vec<Vec<f64>>,
    pub mu: Vec<Vec<f64>>,
    pub norm2: Vec<f64>,
}

fn dot_f64(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

fn dot_i128_f64(a: &[i128], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(&x, &y)| (x as f64) * y).sum()
}

pub fn compute_gram_schmidt(basis: &[Vec<i128>]) -> GramSchmidt {
    let d = basis.len();
    let cols = if d > 0 { basis[0].len() } else { 0 };
    let mut b_star = vec![vec![0.0f64; cols]; d];
    let mut mu = vec![vec![0.0f64; d]; d];
    let mut norm2 = vec![0.0f64; d];

    for i in 0..d {
        let mut v: Vec<f64> = basis[i].iter().map(|&x| x as f64).collect();
        for j in 0..i {
            if norm2[j] > 1e-18 {
                let m = dot_i128_f64(&basis[i], &b_star[j]) / norm2[j];
                mu[i][j] = m;
                for c in 0..cols {
                    v[c] -= m * b_star[j][c];
                }
            }
        }
        norm2[i] = dot_f64(&v, &v);
        b_star[i] = v;
    }
    GramSchmidt { b_star, mu, norm2 }
}

fn update_gs_row(basis: &[Vec<i128>], gs: &mut GramSchmidt, i: usize) {
    let mut v: Vec<f64> = basis[i].iter().map(|&x| x as f64).collect();
    for j in 0..i {
        if gs.norm2[j] > 1e-18 {
            let m = dot_i128_f64(&basis[i], &gs.b_star[j]) / gs.norm2[j];
            gs.mu[i][j] = m;
            for (vc, &bs) in v.iter_mut().zip(gs.b_star[j].iter()) {
                *vc -= m * bs;
            }
        } else {
            gs.mu[i][j] = 0.0;
        }
    }
    gs.norm2[i] = dot_f64(&v, &v);
    gs.b_star[i] = v;
}

/// Exact integer row-operation LLL lattice basis reduction (`delta in (0.25, 1.0)`).
/// Returns total number of Lovasz swaps performed.
pub fn lll_reduce(basis: &mut [Vec<i128>], delta: f64) -> u64 {
    let d = basis.len();
    if d <= 1 {
        return 0;
    }
    let cols = basis[0].len();
    let mut gs = compute_gram_schmidt(basis);
    let mut k = 1usize;
    let mut swaps = 0u64;
    let max_swaps = 200_000u64;

    while k < d && swaps < max_swaps {
        update_gs_row(basis, &mut gs, k);
        // Size-reduce row k against j = k-1 ..= 0 with exact i128 row operations
        let mut modified = false;
        for j in (0..k).rev() {
            let m = gs.mu[k][j];
            if m.abs() > 0.5 {
                let q = m.round() as i128;
                if q != 0 {
                    let row_j = basis[j].clone();
                    for (bk, &bj) in basis[k].iter_mut().zip(row_j.iter()) {
                        *bk -= q * bj;
                    }
                    let qf = q as f64;
                    for l in 0..j {
                        gs.mu[k][l] -= qf * gs.mu[j][l];
                    }
                    gs.mu[k][j] -= qf;
                    modified = true;
                }
            }
        }
        if modified {
            update_gs_row(basis, &mut gs, k);
        }

        // Lovasz condition
        let mu_kk1 = gs.mu[k][k - 1];
        if gs.norm2[k] >= (delta - mu_kk1 * mu_kk1) * gs.norm2[k - 1] {
            k += 1;
        } else {
            basis.swap(k, k - 1);
            swaps += 1;
            update_gs_row(basis, &mut gs, k - 1);
            update_gs_row(basis, &mut gs, k);
            if k > 1 {
                k -= 1;
            }
        }
    }
    let _ = cols;
    swaps
}

/// Babai Nearest-Plane CVP algorithm on an LLL-reduced integer basis.
/// Returns an exact lattice point `v in L(basis)` close to `target`.
pub fn babai_nearest_plane(reduced_basis: &[Vec<i128>], target: &[i128]) -> Vec<i128> {
    let d = reduced_basis.len();
    let cols = target.len();
    let gs = compute_gram_schmidt(reduced_basis);
    let mut w: Vec<f64> = target.iter().map(|&x| x as f64).collect();
    let mut v_int = vec![0i128; cols];

    for i in (0..d).rev() {
        if gs.norm2[i] <= 1e-18 {
            continue;
        }
        let coeff_f = dot_f64(&w, &gs.b_star[i]) / gs.norm2[i];
        let c = coeff_f.round() as i128;
        if c != 0 {
            let cf = c as f64;
            for col in 0..cols {
                v_int[col] += c * reduced_basis[i][col];
                w[col] -= cf * (reduced_basis[i][col] as f64);
            }
        }
    }
    v_int
}

#[derive(Clone, Debug)]
pub struct HnpOutcome {
    pub m_sigs: usize,
    pub ell_bits: u32,
    pub babai_recovered: bool,
    pub kannan_recovered: bool,
    pub any_recovered: bool,
    pub target_norm: f64,
    pub gh_norm: f64,
    pub target_over_gh: f64,
    pub lll_swaps_bv: u64,
    pub lll_swaps_kannan: u64,
}

/// Exact signature count formula preregistered in PROTOCOL.md / SEEDS.json.
pub fn hnp_sig_count(bits: u32, margin_bits: u32, extra_rows: usize) -> usize {
    let m_base = (bits + margin_bits).div_ceil(3) as usize;
    m_base + extra_rows
}

/// Run BOTH Boneh-Venkatesan (m+1)x(m+1) LLL + Babai Nearest-Plane CVP AND
/// Kannan (m+2)x(m+2) LLL-SVP on `m` ECDSA signatures with top-`ell`-bit nonce leakage.
/// At `ell = 0`, `B_0 = N`, `c_i = 0`, and nonces are completely uniform cold nonces.
pub fn solve_hnp_instance(
    curve: &Curve,
    q: EcPoint,
    d_true: u64,
    sigs: &[EcdsaSig],
    nonces: &[u64],
    ell_bits: u32,
    delta: f64,
) -> HnpOutcome {
    let m = sigs.len();
    let n = curve.n;
    let n_i = n as i128;

    let divisor = 1u64 << ell_bits;
    let bound_b = n.div_ceil(divisor);
    let half_b = bound_b / 2;
    let scale_s: i128 = 1i128 << (ell_bits + 1);

    let mut t_vec = Vec::with_capacity(m);
    let mut w_vec = Vec::with_capacity(m);
    let mut e_true = Vec::with_capacity(m);

    for i in 0..m {
        let k = nonces[i];
        // Known top-ell-bit prefix c_i = floor(k / B_ell) * B_ell (zero when ell = 0)
        let k_rem = if ell_bits == 0 { k } else { k % bound_b };
        let c_prefix = k - k_rem;
        let sinv = mod_inv(sigs[i].s, n).expect("valid ECDSA s");
        let ti = mod_mul(sigs[i].r, sinv, n);
        let z_shifted = mod_sub(sigs[i].z, mod_mul(sigs[i].s, c_prefix % n, n), n);
        let ui = mod_mul(z_shifted, sinv, n);
        let wi = mod_sub(ui, half_b % n, n);
        let ei = (k_rem as i128) - (half_b as i128);
        t_vec.push(ti as i128);
        w_vec.push(wi as i128);
        e_true.push(ei);
    }

    // 1. Boneh-Venkatesan (m+1) x (m+1) lattice + Babai Nearest-Plane CVP
    let dim_bv = m + 1;
    let mut bv_basis = vec![vec![0i128; dim_bv]; dim_bv];
    for (i, row) in bv_basis.iter_mut().enumerate().take(m) {
        row[i] = scale_s * n_i;
    }
    for i in 0..m {
        bv_basis[m][i] = scale_s * t_vec[i];
    }
    bv_basis[m][m] = 2;

    let mut u_target = vec![0i128; dim_bv];
    for i in 0..m {
        u_target[i] = -scale_s * w_vec[i];
    }
    u_target[m] = -n_i;

    let lll_swaps_bv = lll_reduce(&mut bv_basis, delta);
    let v_babai = babai_nearest_plane(&bv_basis, &u_target);

    let mut babai_recovered = false;
    for sign in [-1i128, 1i128] {
        let raw = sign * v_babai[m];
        if raw % 2 == 0 {
            let d_cand = (raw / 2).rem_euclid(n_i) as u64;
            if curve.verify_dlog(d_cand, q) {
                babai_recovered = true;
                break;
            }
        }
    }

    // 2. Kannan (m+2) x (m+2) embedded HNP lattice + exact ||v_target|| / GH(L)
    let dim_k = m + 2;
    let mut k_basis = vec![vec![0i128; dim_k]; dim_k];
    for (i, row) in k_basis.iter_mut().enumerate().take(m) {
        row[i] = scale_s * n_i;
    }
    for i in 0..m {
        k_basis[m][i] = scale_s * t_vec[i];
    }
    k_basis[m][m] = 2;
    for i in 0..m {
        k_basis[m + 1][i] = scale_s * w_vec[i];
    }
    k_basis[m + 1][m] = -n_i;
    k_basis[m + 1][m + 1] = n_i;

    // Exact target vector v_true = (S*e_0, ..., S*e_{m-1}, 2*d - N, N)
    let mut norm2_sum = 0.0f64;
    for &ei in &e_true {
        let coord = (scale_s * ei) as f64;
        norm2_sum += coord * coord;
    }
    let d_coord = (2 * (d_true as i128) - n_i) as f64;
    let n_f = n as f64;
    norm2_sum += d_coord * d_coord + n_f * n_f;
    let target_norm = norm2_sum.sqrt();

    // Exact det(L) = 2 * S^m * N^(m+1)
    let ln_det = 2.0f64.ln() + (m as f64) * (scale_s as f64).ln() + ((m + 1) as f64) * n_f.ln();
    let gh_norm = (((dim_k as f64) / (2.0 * PI * E)).sqrt()) * (ln_det / (dim_k as f64)).exp();
    let target_over_gh = target_norm / gh_norm;

    let lll_swaps_kannan = lll_reduce(&mut k_basis, delta);
    let mut kannan_recovered = false;
    for row in &k_basis {
        if row[m + 1].abs() == n_i {
            let sgn = if row[m + 1] > 0 { 1i128 } else { -1i128 };
            let num = sgn * row[m] + n_i;
            if num % 2 == 0 {
                let d_cand = (num / 2).rem_euclid(n_i) as u64;
                if curve.verify_dlog(d_cand, q) {
                    kannan_recovered = true;
                    break;
                }
            }
        }
    }

    HnpOutcome {
        m_sigs: m,
        ell_bits,
        babai_recovered,
        kannan_recovered,
        any_recovered: babai_recovered || kannan_recovered,
        target_norm,
        gh_norm,
        target_over_gh,
        lll_swaps_bv,
        lll_swaps_kannan,
    }
}

// =============================================================================
// STANDARD SINGLE-TARGET W=16 POLLARD RHO (for Panel 1A matched cold baseline)
// =============================================================================

#[derive(Clone, Copy)]
struct StepEntry {
    pt: EcPoint,
    u: u64,
    v: u64,
}

fn build_r_adding_table(
    curve: &Curve,
    q: EcPoint,
    width: usize,
    rng: &mut SplitMix64,
) -> Vec<StepEntry> {
    let mut tbl = Vec::with_capacity(width);
    for _ in 0..width {
        let u = rng.gen_range(1, curve.n);
        let v = rng.gen_range(1, curve.n);
        let p1 = curve.scalar_mul(u, curve.generator());
        let p2 = curve.scalar_mul(v, q);
        let pt = curve.add(p1, p2);
        tbl.push(StepEntry { pt, u, v });
    }
    tbl
}

fn build_pure_g_table(curve: &Curve, width: usize, rng: &mut SplitMix64) -> Vec<(EcPoint, u64)> {
    let mut tbl = Vec::with_capacity(width);
    for _ in 0..width {
        let u = rng.gen_range(1, curve.n);
        let pt = curve.scalar_mul(u, curve.generator());
        tbl.push((pt, u));
    }
    tbl
}

/// Exact single-target W=16 Pollard rho (Brent cycle detection, O(1) memory).
/// Returns `(k_rec, group_steps, ops)`.
pub fn pollard_rho_single_w16(
    curve: &Curve,
    q: EcPoint,
    seed: u64,
) -> (u64, u64, OpCounter) {
    let mut rng = SplitMix64::new(seed);
    let mut ops = OpCounter::new();
    let mut total_steps = 0u64;
    let width = 16usize;

    loop {
        let table = build_r_adding_table(curve, q, width, &mut rng);
        let step_fn = |pt: EcPoint, a: u64, b: u64, ops: &mut OpCounter| -> (EcPoint, u64, u64) {
            let idx = match pt {
                EcPoint::Affine(x, _) => (x as usize) & 15,
                EcPoint::Infinity => 0,
            };
            let e = table[idx];
            let np = curve.add_c(pt, e.pt, ops);
            let na = mod_add(a, e.u, curve.n);
            let nb = mod_add(b, e.v, curve.n);
            (np, na, nb)
        };

        let a0 = rng.gen_range(1, curve.n);
        let b0 = rng.gen_range(1, curve.n);
        let start = curve.add(
            curve.scalar_mul(a0, curve.generator()),
            curve.scalar_mul(b0, q),
        );

        let mut tort = (start, a0, b0);
        let mut hare = step_fn(start, a0, b0, &mut ops);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;

        let mut solved = None;
        while tort.0 != hare.0 {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare.0, hare.1, hare.2, &mut ops);
            total_steps += 1;
            lam += 1;
        }

        let db = mod_sub(hare.2, tort.2, curve.n);
        if db != 0 {
            let da = mod_sub(tort.1, hare.1, curve.n);
            if let Some(inv_db) = mod_inv_c(db, curve.n, &mut ops) {
                let k = mod_mul_c(da, inv_db, curve.n, &mut ops);
                if curve.verify_dlog(k, q) {
                    solved = Some(k);
                }
            }
        }
        if let Some(k) = solved {
            return (k, total_steps, ops);
        }
    }
}

// =============================================================================
// PANEL 2B: Multi-Target L-Instance Pollard Rho (Lockstep + Kuhn-Struik All-L)
// =============================================================================

#[derive(Clone, Debug)]
pub struct MultiTargetTrialResult {
    pub num_targets: usize,
    pub lockstep_first_hit_rounds: u64,
    pub lockstep_first_hit_total_ops: u64,
    pub lockstep_fixed_q1_rounds: u64,
    pub lockstep_first_verified: bool,
    pub lockstep_q1_verified: bool,
    pub ks_all_l_total_steps: u64,
    pub ks_amortized_steps_per_target: f64,
    pub ks_verified_count: usize,
}

/// Run BOTH (1) simultaneous lockstep multi-target W=16 rho (1 base walker + L target walkers,
/// measuring first-target parallel depth & fixed-target Q_1 invariance) AND
/// (2) sequential Kuhn-Struik (2001) all-L-target rho with shared known-log table.
pub fn run_multitarget_trial(
    curve: &Curve,
    targets: &[EcPoint],
    seed: u64,
) -> MultiTargetTrialResult {
    let l = targets.len();
    let n = curve.n;
    let mut rng = SplitMix64::new(seed);
    let pure_g = build_pure_g_table(curve, 16, &mut rng);

    let step_pure_g = |pt: EcPoint, a: u64| -> (EcPoint, u64) {
        let idx = match pt {
            EcPoint::Affine(x, _) => (x as usize) & 15,
            EcPoint::Infinity => 0,
        };
        let (sp, su) = pure_g[idx];
        (curve.add(pt, sp), mod_add(a, su, n))
    };

    // -------------------------------------------------------------------------
    // Protocol 1: Simultaneous Lockstep Multi-Target Rho (base + L target walks)
    // -------------------------------------------------------------------------
    let mut base_tbl: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut targ_tbl: HashMap<u64, (u64, u64, usize)> = HashMap::new();

    let mut base_a = rng.gen_range(1, n);
    let mut base_pt = curve.scalar_mul(base_a, curve.generator());

    let mut t_pts = Vec::with_capacity(l);
    let mut t_as = Vec::with_capacity(l);
    for &qt in targets {
        let a0 = rng.gen_range(1, n);
        let p0 = curve.add(qt, curve.scalar_mul(a0, curve.generator()));
        t_pts.push(p0);
        t_as.push(a0);
    }

    let mut first_hit_rounds = 0u64;
    let mut first_hit_total_ops = 0u64;
    let mut first_verified = false;
    let mut fixed_q1_rounds = 0u64;
    let mut q1_verified = false;
    let mut total_lockstep_ops = 0u64;
    let mut rounds = 0u64;

    let try_solve_match = |y_t: u64, a_t: u64, y_b: u64, a_b: u64, j: usize| -> Option<u64> {
        let cand = if y_t == y_b {
            mod_sub(a_b, a_t, n)
        } else {
            mod_sub(mod_sub(0, a_b, n), a_t, n)
        };
        if curve.verify_dlog(cand, targets[j]) {
            Some(cand)
        } else {
            None
        }
    };

    while !q1_verified {
        rounds += 1;

        // 1. Advance base walker
        let (nb_pt, nb_a) = step_pure_g(base_pt, base_a);
        total_lockstep_ops += 1;
        base_pt = nb_pt;
        base_a = nb_a;

        if let EcPoint::Affine(bx, by) = base_pt {
            if let Some(&(ty, ta, j)) = targ_tbl.get(&bx) {
                if try_solve_match(ty, ta, by, base_a, j).is_some() {
                    if !first_verified {
                        first_verified = true;
                        first_hit_rounds = rounds;
                        first_hit_total_ops = total_lockstep_ops;
                    }
                    if j == 0 && !q1_verified {
                        q1_verified = true;
                        fixed_q1_rounds = rounds;
                    }
                }
            }
            if let std::collections::hash_map::Entry::Vacant(e) = base_tbl.entry(bx) {
                e.insert((by, base_a));
            } else {
                // Avoid self-cycle on base walk
                base_a = rng.gen_range(1, n);
                base_pt = curve.scalar_mul(base_a, curve.generator());
            }
        }

        if q1_verified && first_verified {
            break;
        }

        // 2. Advance target walkers (once first target is hit, only Q_0 is needed to finish Q_1 timing)
        let active_limit = if first_verified { 1 } else { l };
        for j in 0..active_limit {
            let (nt_pt, nt_a) = step_pure_g(t_pts[j], t_as[j]);
            total_lockstep_ops += 1;
            t_pts[j] = nt_pt;
            t_as[j] = nt_a;

            if let EcPoint::Affine(tx, ty) = t_pts[j] {
                if let Some(&(by, ba)) = base_tbl.get(&tx) {
                    if try_solve_match(ty, t_as[j], by, ba, j).is_some() {
                        if !first_verified {
                            first_verified = true;
                            first_hit_rounds = rounds;
                            first_hit_total_ops = total_lockstep_ops;
                        }
                        if j == 0 && !q1_verified {
                            q1_verified = true;
                            fixed_q1_rounds = rounds;
                            break;
                        }
                    }
                }
                if let Some(&(_, _, prev_j)) = targ_tbl.get(&tx) {
                    if prev_j == j {
                        // Avoid self-cycle on target j
                        let a_new = rng.gen_range(1, n);
                        t_as[j] = a_new;
                        t_pts[j] = curve.add(targets[j], curve.scalar_mul(a_new, curve.generator()));
                    }
                } else {
                    targ_tbl.insert(tx, (ty, t_as[j], j));
                }
            }
        }
    }

    // -------------------------------------------------------------------------
    // Protocol 2: Sequential Kuhn-Struik (2001) All-L-Target Rho
    // -------------------------------------------------------------------------
    let mut known_tbl: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut ks_total_steps = 0u64;
    let mut ks_verified = 0usize;

    // Target 0: solve via W=16 r-adding walk and populate known_tbl with its trail
    {
        let q0 = targets[0];
        let mut solved_k0 = None;
        let mut trail: Vec<(u64, u64, u64, u64)> = Vec::new();
        while solved_k0.is_none() {
            trail.clear();
            let mut local_map: HashMap<u64, (u64, u64, u64)> = HashMap::new();
            let r_tbl = build_r_adding_table(curve, q0, 16, &mut rng);
            let mut a = rng.gen_range(1, n);
            let mut b = rng.gen_range(1, n);
            let mut pt = curve.add(curve.scalar_mul(a, curve.generator()), curve.scalar_mul(b, q0));
            loop {
                let idx = match pt {
                    EcPoint::Affine(x, _) => (x as usize) & 15,
                    EcPoint::Infinity => 0,
                };
                let e = r_tbl[idx];
                pt = curve.add(pt, e.pt);
                a = mod_add(a, e.u, n);
                b = mod_add(b, e.v, n);
                ks_total_steps += 1;

                if let EcPoint::Affine(x, y) = pt {
                    if let Some(&(oy, oa, ob)) = local_map.get(&x) {
                        let (da, db) = if y == oy {
                            (mod_sub(oa, a, n), mod_sub(b, ob, n))
                        } else {
                            (mod_sub(0, mod_add(oa, a, n), n), mod_add(b, ob, n))
                        };
                        if db != 0 {
                            if let Some(inv_db) = mod_inv(db, n) {
                                let cand = mod_mul(da, inv_db, n);
                                if curve.verify_dlog(cand, q0) {
                                    solved_k0 = Some(cand);
                                    break;
                                }
                            }
                        }
                        break;
                    }
                    local_map.insert(x, (y, a, b));
                    trail.push((x, y, a, b));
                }
            }
        }
        let k0 = solved_k0.unwrap();
        ks_verified += 1;
        for (x, y, a, b) in trail {
            let log_pt = mod_add(a, mod_mul(b, k0, n), n);
            known_tbl.entry(x).or_insert((y, log_pt));
        }
    }

    // Targets 1..L-1: pure-G W=16 walk from Q_j until hitting shared known_tbl
    for &qj in targets.iter().skip(1) {
        let mut solved_kj = None;
        let mut trail: Vec<(u64, u64, u64)> = Vec::new();
        let mut local_seen: HashMap<u64, ()> = HashMap::new();
        let mut a = rng.gen_range(1, n);
        let mut pt = curve.add(qj, curve.scalar_mul(a, curve.generator()));

        while solved_kj.is_none() {
            let (npt, na) = step_pure_g(pt, a);
            ks_total_steps += 1;
            pt = npt;
            a = na;

            if let EcPoint::Affine(x, y) = pt {
                if let Some(&(ky, klog)) = known_tbl.get(&x) {
                    let cand = if y == ky {
                        mod_sub(klog, a, n)
                    } else {
                        mod_sub(mod_sub(0, klog, n), a, n)
                    };
                    if curve.verify_dlog(cand, qj) {
                        solved_kj = Some(cand);
                        break;
                    }
                }
                if let std::collections::hash_map::Entry::Vacant(e) = local_seen.entry(x) {
                    e.insert(());
                    trail.push((x, y, a));
                } else {
                    // Self-cycle before hitting known_tbl -> fresh random offset
                    a = rng.gen_range(1, n);
                    pt = curve.add(qj, curve.scalar_mul(a, curve.generator()));
                }
            }
        }
        let kj = solved_kj.unwrap();
        ks_verified += 1;
        for (x, y, a_pt) in trail {
            let log_pt = mod_add(a_pt, kj, n);
            known_tbl.entry(x).or_insert((y, log_pt));
        }
    }

    MultiTargetTrialResult {
        num_targets: l,
        lockstep_first_hit_rounds: first_hit_rounds,
        lockstep_first_hit_total_ops: first_hit_total_ops,
        lockstep_fixed_q1_rounds: fixed_q1_rounds,
        lockstep_first_verified: first_verified,
        lockstep_q1_verified: q1_verified,
        ks_all_l_total_steps: ks_total_steps,
        ks_amortized_steps_per_target: (ks_total_steps as f64) / (l as f64),
        ks_verified_count: ks_verified,
    }
}

// =============================================================================
// PANEL 3: Montgomery B-Way Simultaneous Batch Inversion & B-Lane Pollard Rho
// =============================================================================

/// Exact Montgomery simultaneous B-way batch inversion:
/// Computes `out[i] = zs[i]^(-1) mod p` for all nonzero `zs[i]` (0 -> 0)
/// using EXACTLY `1` modular inversion and `3*(B - 1)` modular multiplications (when B >= 1).
pub fn montgomery_batch_inv(
    zs: &[u64],
    p: u64,
    out: &mut [u64],
    prefix: &mut [u64],
    ops: &mut OpCounter,
) {
    let b = zs.len();
    debug_assert_eq!(out.len(), b);
    debug_assert_eq!(prefix.len(), b);
    if b == 0 {
        return;
    }
    if b == 1 {
        out[0] = if zs[0] == 0 {
            0
        } else {
            mod_inv_c(zs[0], p, ops).unwrap_or(0)
        };
        return;
    }

    let z0 = if zs[0] == 0 { 1 } else { zs[0] };
    prefix[0] = z0;
    for i in 1..b {
        let zi = if zs[i] == 0 { 1 } else { zs[i] };
        prefix[i] = mod_mul_c(prefix[i - 1], zi, p, ops);
    }

    let mut acc_inv = mod_inv_c(prefix[b - 1], p, ops).expect("nonzero product mod prime p");

    for i in (1..b).rev() {
        let zi = if zs[i] == 0 { 1 } else { zs[i] };
        let inv_i = mod_mul_c(acc_inv, prefix[i - 1], p, ops);
        acc_inv = mod_mul_c(acc_inv, zi, p, ops);
        out[i] = if zs[i] == 0 { 0 } else { inv_i };
    }
    out[0] = if zs[0] == 0 { 0 } else { acc_inv };
}

/// Fast zero-overhead open-addressed hash table for collision detection in Panel 3.
#[derive(Clone, Copy)]
struct FlatSlot {
    x: u64,
    y: u64,
    a: u64,
    b: u64,
    occupied: bool,
}

impl FlatSlot {
    const EMPTY: Self = Self {
        x: 0,
        y: 0,
        a: 0,
        b: 0,
        occupied: false,
    };
}

struct FlatCollisionTable {
    slots: Vec<FlatSlot>,
    mask: usize,
    count: usize,
}

impl FlatCollisionTable {
    fn new(min_cap: usize) -> Self {
        let cap = min_cap.next_power_of_two().max(256);
        Self {
            slots: vec![FlatSlot::EMPTY; cap],
            mask: cap - 1,
            count: 0,
        }
    }

    fn clear(&mut self) {
        for s in &mut self.slots {
            s.occupied = false;
        }
        self.count = 0;
    }

    #[inline]
    fn probe_or_insert(&mut self, x: u64, y: u64, a: u64, b: u64) -> Option<(u64, u64, u64)> {
        if self.count * 2 >= self.slots.len() {
            self.grow();
        }
        let mut idx = (x as usize) & self.mask;
        loop {
            let s = self.slots[idx];
            if !s.occupied {
                self.slots[idx] = FlatSlot {
                    x,
                    y,
                    a,
                    b,
                    occupied: true,
                };
                self.count += 1;
                return None;
            }
            if s.x == x {
                return Some((s.y, s.a, s.b));
            }
            idx = (idx + 1) & self.mask;
        }
    }

    fn grow(&mut self) {
        let new_cap = self.slots.len() * 2;
        let new_mask = new_cap - 1;
        let mut new_slots = vec![FlatSlot::EMPTY; new_cap];
        for s in &self.slots {
            if s.occupied {
                let mut idx = (s.x as usize) & new_mask;
                while new_slots[idx].occupied {
                    idx = (idx + 1) & new_mask;
                }
                new_slots[idx] = *s;
            }
        }
        self.slots = new_slots;
        self.mask = new_mask;
    }
}

#[derive(Clone, Copy, Debug)]
pub struct BatchRhoSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub group_steps: u64,
    pub batch_calls: u64,
    pub ops: OpCounter,
    pub walk_wall_ms: f64,
}

/// Parallel B-lane W=16 r-adding Pollard rho using exact Montgomery B-way simultaneous
/// batch inversion (`1 inv + 3(B-1) mul` per batch of B affine EC additions).
pub fn pollard_rho_montgomery_batch(
    curve: &Curve,
    q: EcPoint,
    batch_b: usize,
    seed: u64,
) -> BatchRhoSolveResult {
    assert!(batch_b >= 1);
    let mut rng = SplitMix64::new(seed);
    let p = curve.p;
    let n = curve.n;
    let r_table = build_r_adding_table(curve, q, 16, &mut rng);

    let est_sqrt = (n as f64).sqrt().ceil() as usize;
    let mut table = FlatCollisionTable::new(est_sqrt * 6);
    let mut ops = OpCounter::new();
    let mut group_steps = 0u64;
    let mut batch_calls = 0u64;

    let mut lane_pts = Vec::with_capacity(batch_b);
    let mut lane_a = Vec::with_capacity(batch_b);
    let mut lane_b = Vec::with_capacity(batch_b);
    for _ in 0..batch_b {
        let a0 = rng.gen_range(1, n);
        let b0 = rng.gen_range(1, n);
        let pt = curve.add(curve.scalar_mul(a0, curve.generator()), curve.scalar_mul(b0, q));
        lane_pts.push(pt);
        lane_a.push(a0);
        lane_b.push(b0);
    }

    let mut step_idx = vec![0usize; batch_b];
    let mut dx_buf = vec![0u64; batch_b];
    let mut dy_buf = vec![0u64; batch_b];
    let mut inv_buf = vec![0u64; batch_b];
    let mut prefix_buf = vec![0u64; batch_b];

    // Time steady-state B-lane walk (excluding one-time table allocation & starting-point setup)
    let t_walk = Instant::now();

    loop {
        // 1. Prepare batch of B differences Δx_l = x(M_w) - x(P_l) mod p
        for l in 0..batch_b {
            match lane_pts[l] {
                EcPoint::Affine(x1, y1) => {
                    let w = (x1 as usize) & 15;
                    step_idx[l] = w;
                    match r_table[w].pt {
                        EcPoint::Affine(x2, y2) if x1 != x2 => {
                            dx_buf[l] = mod_sub(x2, x1, p);
                            dy_buf[l] = mod_sub(y2, y1, p);
                        }
                        _ => {
                            dx_buf[l] = 0;
                            dy_buf[l] = 0;
                        }
                    }
                }
                EcPoint::Infinity => {
                    step_idx[l] = 0;
                    dx_buf[l] = 0;
                    dy_buf[l] = 0;
                }
            }
        }

        // 2. Simultaneous Montgomery B-way batch inversion
        montgomery_batch_inv(&dx_buf, p, &mut inv_buf, &mut prefix_buf, &mut ops);
        batch_calls += 1;

        // 3. Complete all B affine EC additions & check shared collision table
        for l in 0..batch_b {
            let w = step_idx[l];
            let entry = r_table[w];
            let next_pt = if dx_buf[l] != 0 {
                if let (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, _)) = (lane_pts[l], entry.pt) {
                    let lam = mod_mul_c(dy_buf[l], inv_buf[l], p, &mut ops);
                    let lam2 = mod_mul_c(lam, lam, p, &mut ops);
                    let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
                    let y3 = mod_sub(mod_mul_c(lam, mod_sub(x1, x3, p), p, &mut ops), y1, p);
                    EcPoint::Affine(x3, y3)
                } else {
                    curve.add_c(lane_pts[l], entry.pt, &mut ops)
                }
            } else {
                curve.add_c(lane_pts[l], entry.pt, &mut ops)
            };

            let na = mod_add(lane_a[l], entry.u, n);
            let nb = mod_add(lane_b[l], entry.v, n);
            lane_pts[l] = next_pt;
            lane_a[l] = na;
            lane_b[l] = nb;
            group_steps += 1;

            if let EcPoint::Affine(x3, y3) = next_pt {
                if let Some((oy, oa, ob)) = table.probe_or_insert(x3, y3, na, nb) {
                    let (da, db) = if y3 == oy {
                        (mod_sub(oa, na, n), mod_sub(nb, ob, n))
                    } else {
                        (mod_sub(0, mod_add(oa, na, n), n), mod_add(nb, ob, n))
                    };
                    if db != 0 {
                        if let Some(inv_db) = mod_inv(db, n) {
                            let cand = mod_mul(da, inv_db, n);
                            if curve.verify_dlog(cand, q) {
                                return BatchRhoSolveResult {
                                    k_rec: cand,
                                    verified: true,
                                    group_steps,
                                    batch_calls,
                                    ops,
                                    walk_wall_ms: t_walk.elapsed().as_secs_f64() * 1e3,
                                };
                            }
                        }
                    }
                    // Degenerate collision: re-randomize this lane
                    let a_new = rng.gen_range(1, n);
                    let b_new = rng.gen_range(1, n);
                    lane_a[l] = a_new;
                    lane_b[l] = b_new;
                    lane_pts[l] = curve.add(
                        curve.scalar_mul(a_new, curve.generator()),
                        curve.scalar_mul(b_new, q),
                    );
                }
            }
        }

        if group_steps > 20 * (est_sqrt as u64).max(64) {
            table.clear();
        }
    }
}

// =============================================================================
// OLS LINEAR REGRESSION WITH 95% CONFIDENCE INTERVALS
// =============================================================================

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0..=1 => 12.7062,
        2 => 4.3027,
        3 => 3.1824,
        4 => 2.7764,
        5 => 2.5706,
        6 => 2.4469,
        7 => 2.3646,
        8 => 2.3060,
        9 => 2.2622,
        10 => 2.2281,
        11..=12 => 2.1788,
        13..=15 => 2.1314,
        16..=20 => 2.0860,
        21..=30 => 2.0423,
        _ => 1.9600,
    }
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n == ys.len() && n >= 2);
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
        let err = ys[i] - (slope * xs[i] + intercept);
        sse += err * err;
    }
    let r2 = if syy > 1e-18 {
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
    let half = t_crit_95(df) * se_slope;
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: slope - half,
        ci95_hi: slope + half,
        n,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_curve_generation_and_ecdsa_roundtrip() {
        let mut rng = SplitMix64::new(123456789);
        for &bits in &[16u32, 20, 24] {
            let c = generate_prime_order_curve(bits, &mut rng);
            assert!(is_prime(c.p));
            assert!(is_prime(c.n));
            assert_ne!(c.p, c.n);
            assert!(c.is_on_curve(c.generator()));
            assert_eq!(c.scalar_mul(c.n, c.generator()), EcPoint::Infinity);

            let d = rng.gen_range(2, c.n - 1);
            let q = c.scalar_mul(d, c.generator());
            let z = rng.gen_range(1, c.n);
            let k = rng.gen_range(1, c.n);
            let sig = ecdsa_sign(&c, d, z, k).expect("sign");
            assert!(ecdsa_verify(&c, q, sig));
        }
    }

    #[test]
    fn test_linear_recurrence_known_and_unknown_ab() {
        let mut rng = SplitMix64::new(987654321);
        let c = generate_prime_order_curve(22, &mut rng);
        for _ in 0..10 {
            let d = rng.gen_range(2, c.n - 1);
            let q = c.scalar_mul(d, c.generator());
            let a = rng.gen_range(2, c.n - 1);
            let b = rng.gen_range(1, c.n - 1);
            let mut k = rng.gen_range(2, c.n - 1);
            let mut sigs = Vec::new();
            for _ in 0..4 {
                let z = rng.gen_range(1, c.n);
                let sig = ecdsa_sign(&c, d, z, k).expect("sig");
                assert!(ecdsa_verify(&c, q, sig));
                sigs.push(sig);
                k = mod_add(mod_mul(a, k, c.n), b, c.n);
            }
            let arr: [EcdsaSig; 4] = [sigs[0], sigs[1], sigs[2], sigs[3]];
            let mut ops1 = OpCounter::new();
            let d1 = recover_ecdsa_recurrence_known_ab(c.n, arr[0], arr[1], a, b, &mut ops1)
                .expect("known ab");
            assert_eq!(d1, d);
            assert_eq!(ops1.finv, 1);

            let mut ops2 = OpCounter::new();
            let (d2, a2, b2) =
                recover_ecdsa_recurrence_unknown_ab(&c, q, &arr, &mut ops2).expect("unknown ab");
            assert_eq!(d2, d);
            assert_eq!(a2, a);
            assert_eq!(b2, b);
        }
    }

    #[test]
    fn test_hnp_biased_positive_and_cold_null() {
        let mut rng = SplitMix64::new(20261225);
        let c = generate_prime_order_curve(20, &mut rng);
        let d = rng.gen_range(2, c.n - 1);
        let q = c.scalar_mul(d, c.generator());
        let m = hnp_sig_count(20, 10, 3);

        let mut sigs = Vec::with_capacity(m);
        let mut nonces = Vec::with_capacity(m);
        while sigs.len() < m {
            let k = rng.gen_range(1, c.n);
            let z = rng.gen_range(1, c.n);
            if let Some(s) = ecdsa_sign(&c, d, z, k) {
                sigs.push(s);
                nonces.push(k);
            }
        }

        // ell = 6 positive control MUST recover with ratio < 1
        let res_pos = solve_hnp_instance(&c, q, d, &sigs, &nonces, 6, 0.99);
        assert!(res_pos.any_recovered, "expected HNP recovery at ell=6");
        assert!(res_pos.babai_recovered, "expected Babai CVP recovery at ell=6");
        assert!(res_pos.kannan_recovered, "expected Kannan SVP recovery at ell=6");
        assert!(res_pos.target_over_gh < 1.0);

        // ell = 0 cold uniform nonce MUST fail with ratio > 1
        let res_cold = solve_hnp_instance(&c, q, d, &sigs, &nonces, 0, 0.99);
        assert!(!res_cold.any_recovered, "expected 0 recovery at ell=0");
        assert!(res_cold.target_over_gh > 1.0);
    }

    #[test]
    fn test_montgomery_batch_inversion_exactness_and_op_count() {
        let mut rng = SplitMix64::new(5551234);
        let p = 1_048_583u64; // prime
        assert!(is_prime(p));
        for &b in &[1usize, 4, 16, 64] {
            let zs: Vec<u64> = (0..b).map(|_| rng.gen_range(1, p)).collect();
            let mut out = vec![0u64; b];
            let mut prefix = vec![0u64; b];
            let mut ops = OpCounter::new();
            montgomery_batch_inv(&zs, p, &mut out, &mut prefix, &mut ops);
            assert_eq!(ops.finv, 1);
            assert_eq!(ops.fmul, 3 * (b as u64 - 1));
            for i in 0..b {
                assert_eq!(out[i], mod_inv(zs[i], p).unwrap());
                assert_eq!(mod_mul(zs[i], out[i], p), 1);
            }
        }
    }

    #[test]
    fn test_batch_rho_and_multitarget_rho_verified() {
        let mut rng = SplitMix64::new(777888999);
        let c = generate_prime_order_curve(16, &mut rng);
        let d = rng.gen_range(2, c.n - 1);
        let q = c.scalar_mul(d, c.generator());

        for &b in &[1usize, 4, 16] {
            let r = pollard_rho_montgomery_batch(&c, q, b, 4242 + b as u64);
            assert!(r.verified);
            assert_eq!(r.k_rec, d);
        }

        let mut targets = Vec::new();
        for _ in 0..4 {
            let k = rng.gen_range(2, c.n - 1);
            targets.push(c.scalar_mul(k, c.generator()));
        }
        let mt = run_multitarget_trial(&c, &targets, 9999);
        assert!(mt.lockstep_first_verified);
        assert!(mt.lockstep_q1_verified);
        assert_eq!(mt.ks_verified_count, 4);
    }
}
