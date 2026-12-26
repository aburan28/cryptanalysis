#![forbid(unsafe_code)]

use std::collections::{BTreeMap, HashMap};
use std::mem::size_of;

// ============================================================================
// 1. Deterministic PRNG (SplitMix64) & Elementary Number Theory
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

    pub fn gen_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        assert!(lo < hi_excl);
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub mod_muls: u64,
    pub gcds: u64,
}

impl OpCounter {
    pub fn total_ops(&self) -> u64 {
        self.mod_muls + self.gcds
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

#[inline]
pub fn mod_mul_c(a: u64, b: u64, m: u64, ops: &mut OpCounter) -> u64 {
    ops.mod_muls += 1;
    mod_mul(a, b, m)
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, m);
        }
        exp >>= 1;
        if exp > 0 {
            base = mod_mul(base, base, m);
        }
    }
    res
}

pub fn mod_pow_c(mut base: u64, mut exp: u64, m: u64, ops: &mut OpCounter) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul_c(res, base, m, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = mod_mul_c(base, base, m, ops);
        }
    }
    res
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn gcd_u64_c(a: u64, b: u64, ops: &mut OpCounter) -> u64 {
    ops.gcds += 1;
    gcd_u64(a, b)
}

/// Returns Ok(inv) if gcd(a, m) == 1, or Err(g) with g = gcd(a, m) > 1.
pub fn mod_inv_or_gcd(a: u64, m: u64) -> Result<u64, u64> {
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
        return Err(r as u64);
    }
    if t < 0 {
        t += i128::from(m);
    }
    Ok(t as u64)
}

pub fn mod_inv_or_gcd_c(a: u64, m: u64, ops: &mut OpCounter) -> Result<u64, u64> {
    ops.gcds += 1;
    mod_inv_or_gcd(a, m)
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
        if a % n == 0 {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

pub fn primes_up_to(limit: u64) -> Vec<u64> {
    if limit < 2 {
        return Vec::new();
    }
    let n = limit as usize;
    let mut sieve = vec![true; n + 1];
    sieve[0] = false;
    sieve[1] = false;
    let mut i = 2usize;
    while i * i <= n {
        if sieve[i] {
            let mut j = i * i;
            while j <= n {
                sieve[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    (2..=n).filter(|&k| sieve[k]).map(|k| k as u64).collect()
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

pub fn legendre(a: u64, p: u64) -> i32 {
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

pub fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if legendre(n, p) != 1 {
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
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut tt = t;
        let mut i = 0u32;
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

/// Exact prime factorization of `n` (sorted prime-power pairs `(q, e)`).
pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    if n <= 1 {
        return out;
    }
    let mut d = 2u64;
    while d * d <= n && d <= 1000 {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        let mut stack = vec![n];
        let mut raw = Vec::new();
        while let Some(v) = stack.pop() {
            if v == 1 {
                continue;
            }
            if is_prime_u64(v) {
                raw.push(v);
                continue;
            }
            let f = rho_split_exact(v);
            stack.push(f);
            stack.push(v / f);
        }
        raw.sort_unstable();
        for q in raw {
            if let Some(last) = out.last_mut() {
                if last.0 == q {
                    last.1 += 1;
                    continue;
                }
            }
            out.push((q, 1));
        }
    }
    out.sort_unstable_by_key(|&(q, _)| q);
    out
}

fn rho_split_exact(n: u64) -> u64 {
    if n.is_multiple_of(2) {
        return 2;
    }
    for c in 1u64..1000 {
        let mut x = 2u64 % n;
        let mut y = x;
        let mut d = 1u64;
        while d == 1 {
            x = mod_add(mod_mul(x, x, n), c, n);
            y = mod_add(mod_mul(y, y, n), c, n);
            y = mod_add(mod_mul(y, y, n), c, n);
            let diff = x.abs_diff(y);
            d = gcd_u64(diff, n);
        }
        if d > 1 && d < n {
            return d;
        }
    }
    // Fallback trial division
    let mut d = 3u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return d;
        }
        d += 2;
    }
    n
}

pub fn largest_prime_factor(n: u64) -> u64 {
    factor_u64(n).last().map(|&(q, _)| q).unwrap_or(1)
}

pub fn is_b_smooth(n: u64, b: u64) -> bool {
    largest_prime_factor(n) <= b
}

pub fn crt_pair(r1: u64, m1: u64, r2: u64, m2: u64) -> (u64, u64) {
    let inv = mod_inv_or_gcd(m1 % m2, m2).expect("CRT moduli must be coprime");
    let diff = mod_sub(r2 % m2, r1 % m2, m2);
    let k = mod_mul(diff, inv, m2);
    let m = m1 * m2;
    let r = (u128::from(r1) + u128::from(m1) * u128::from(k)) % u128::from(m);
    (r as u64, m)
}

// ============================================================================
// 2. Panel 1: Stage-1 + Stage-2 Montgomery x-only ECM, Brent Rho, Pollard p-1
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MontPoint {
    pub x: u64,
    pub z: u64,
}

#[inline]
pub fn mont_x_dbl(p: MontPoint, a24: u64, m: u64, ops: &mut OpCounter) -> MontPoint {
    let sum = mod_add(p.x, p.z, m);
    let dif = mod_sub(p.x, p.z, m);
    let u = mod_mul_c(sum, sum, m, ops);
    let v = mod_mul_c(dif, dif, m, ops);
    let w = mod_sub(u, v, m);
    let x2 = mod_mul_c(u, v, m, ops);
    let a24w = mod_mul_c(a24, w, m, ops);
    let z2 = mod_mul_c(w, mod_add(v, a24w, m), m, ops);
    MontPoint { x: x2, z: z2 }
}

#[inline]
pub fn mont_x_add(
    p1: MontPoint,
    p2: MontPoint,
    diff: MontPoint,
    m: u64,
    ops: &mut OpCounter,
) -> MontPoint {
    let u = mod_mul_c(mod_sub(p1.x, p1.z, m), mod_add(p2.x, p2.z, m), m, ops);
    let v = mod_mul_c(mod_add(p1.x, p1.z, m), mod_sub(p2.x, p2.z, m), m, ops);
    let s = mod_add(u, v, m);
    let d = mod_sub(u, v, m);
    let s2 = mod_mul_c(s, s, m, ops);
    let d2 = mod_mul_c(d, d, m, ops);
    if diff.z == 1 {
        let z_plus = mod_mul_c(diff.x, d2, m, ops);
        MontPoint { x: s2, z: z_plus }
    } else {
        let x_plus = mod_mul_c(diff.z, s2, m, ops);
        let z_plus = mod_mul_c(diff.x, d2, m, ops);
        MontPoint {
            x: x_plus,
            z: z_plus,
        }
    }
}

pub fn mont_ladder(
    p: MontPoint,
    k: u128,
    a24: u64,
    m: u64,
    ops: &mut OpCounter,
) -> MontPoint {
    if k == 0 {
        return MontPoint { x: 1, z: 0 };
    }
    if k == 1 {
        return p;
    }
    let mut r0 = p;
    let mut r1 = mont_x_dbl(p, a24, m, ops);
    let bits = 128 - k.leading_zeros();
    for i in (0..(bits - 1)).rev() {
        if ((k >> i) & 1) == 1 {
            r0 = mont_x_add(r0, r1, p, m, ops);
            r1 = mont_x_dbl(r1, a24, m, ops);
        } else {
            r1 = mont_x_add(r0, r1, p, m, ops);
            r0 = mont_x_dbl(r0, a24, m, ops);
        }
    }
    r0
}

/// Montgomery batch inversion mod M. Returns Ok(inverses) or Err(factor) if gcd splits M.
fn mont_batch_inv(zs: &[u64], m: u64, ops: &mut OpCounter) -> Result<Vec<u64>, u64> {
    if zs.is_empty() {
        return Ok(Vec::new());
    }
    let mut pref = Vec::with_capacity(zs.len());
    let mut acc = 1u64;
    for &z in zs {
        pref.push(acc);
        acc = mod_mul_c(acc, z, m, ops);
    }
    let mut inv_acc = match mod_inv_or_gcd_c(acc, m, ops) {
        Ok(inv) => inv,
        Err(g) => {
            if g > 1 && g < m {
                return Err(g);
            }
            // Individual scan when product hits M
            for &z in zs {
                let gz = gcd_u64_c(z, m, ops);
                if gz > 1 && gz < m {
                    return Err(gz);
                }
            }
            return Err(m);
        }
    };
    let mut out = vec![0u64; zs.len()];
    for i in (0..zs.len()).rev() {
        out[i] = mod_mul_c(inv_acc, pref[i], m, ops);
        inv_acc = mod_mul_c(inv_acc, zs[i], m, ops);
    }
    Ok(out)
}

#[derive(Clone, Debug)]
pub struct EcmFactorResult {
    pub factor: u64,
    pub stage_hit: u8, // 0 = setup gcd, 1 = stage 1, 2 = stage 2
    pub curves_tried: u64,
    pub ops: OpCounter,
}

/// Precompute Stage-1 power of 2 and chunked u128 odd prime-power products up to B1.
pub fn ecm_stage1_chunks(b1: u64) -> (u32, Vec<u128>) {
    let primes = primes_up_to(b1);
    let mut pow2 = 0u32;
    let mut chunks = Vec::new();
    let mut cur: u128 = 1;
    let limit: u128 = 1u128 << 120;
    for p in primes {
        let mut pe = p;
        let mut e = 1u32;
        while pe.saturating_mul(p) <= b1 {
            pe *= p;
            e += 1;
        }
        if p == 2 {
            pow2 = e;
            continue;
        }
        if cur > limit / u128::from(pe) {
            chunks.push(cur);
            cur = u128::from(pe);
        } else {
            cur *= u128::from(pe);
        }
    }
    if cur > 1 {
        chunks.push(cur);
    }
    (pow2, chunks)
}

/// Stage-1 + Stage-2 Montgomery x-only Lenstra ECM using Suyama torsion-12 curves.
pub fn ecm_factor_stage12(
    m: u64,
    b1: u64,
    b2: u64,
    d_step: u64,
    max_curves: u64,
    rng: &mut SplitMix64,
) -> Option<EcmFactorResult> {
    let mut ops = OpCounter::default();
    if m.is_multiple_of(2) {
        return Some(EcmFactorResult {
            factor: 2,
            stage_hit: 0,
            curves_tried: 0,
            ops,
        });
    }
    let (pow2, odd_chunks) = ecm_stage1_chunks(b1);
    let stage2_primes: Vec<u64> = primes_up_to(b2)
        .into_iter()
        .filter(|&p| p > b1)
        .collect();

    // Coprime offsets d in [1, D/2] for Stage 2
    let baby_offsets: Vec<u64> = (1..=(d_step / 2))
        .filter(|&d| gcd_u64(d, d_step) == 1)
        .collect();

    for curve_idx in 1..=max_curves {
        let sigma = rng.gen_range(6, m - 1);
        // Suyama's parameterization: u = sigma^2 - 5, v = 4*sigma
        let s2 = mod_mul_c(sigma, sigma, m, &mut ops);
        let u = mod_sub(s2, 5 % m, m);
        let v = mod_mul_c(4 % m, sigma, m, &mut ops);
        let diff = mod_sub(v, u, m);
        let u2 = mod_mul_c(u, u, m, &mut ops);
        let u3 = mod_mul_c(u2, u, m, &mut ops);
        let v2 = mod_mul_c(v, v, m, &mut ops);
        let v3 = mod_mul_c(v2, v, m, &mut ops);
        let d2 = mod_mul_c(diff, diff, m, &mut ops);
        let d3 = mod_mul_c(d2, diff, m, &mut ops);
        let three_u_v = mod_add(mod_mul_c(3 % m, u, m, &mut ops), v, m);
        let num_a24 = mod_mul_c(d3, three_u_v, m, &mut ops);
        let den_a24 = mod_mul_c(mod_mul_c(16 % m, u3, m, &mut ops), v, m, &mut ops);

        let inv_den = match mod_inv_or_gcd_c(den_a24, m, &mut ops) {
            Ok(inv) => inv,
            Err(g) => {
                if g > 1 && g < m {
                    return Some(EcmFactorResult {
                        factor: g,
                        stage_hit: 0,
                        curves_tried: curve_idx,
                        ops,
                    });
                }
                continue;
            }
        };
        let a24 = mod_mul_c(num_a24, inv_den, m, &mut ops);

        // Normalize initial point P0 = (u^3 / v^3 : 1) so Z_d = 1 saves 1 mul per xADD
        let inv_v3 = match mod_inv_or_gcd_c(v3, m, &mut ops) {
            Ok(inv) => inv,
            Err(g) => {
                if g > 1 && g < m {
                    return Some(EcmFactorResult {
                        factor: g,
                        stage_hit: 0,
                        curves_tried: curve_idx,
                        ops,
                    });
                }
                continue;
            }
        };
        let mut pt = MontPoint {
            x: mod_mul_c(u3, inv_v3, m, &mut ops),
            z: 1,
        };

        // Stage 1: pure doublings for 2^e2
        for _ in 0..pow2 {
            pt = mont_x_dbl(pt, a24, m, &mut ops);
        }
        // Stage 1: odd prime-power chunks
        let mut curve_aborted = false;
        for &chunk in &odd_chunks {
            if pt.z != 1 {
                match mod_inv_or_gcd_c(pt.z, m, &mut ops) {
                    Ok(inv) => {
                        pt = MontPoint {
                            x: mod_mul_c(pt.x, inv, m, &mut ops),
                            z: 1,
                        };
                    }
                    Err(g) => {
                        if g > 1 && g < m {
                            return Some(EcmFactorResult {
                                factor: g,
                                stage_hit: 1,
                                curves_tried: curve_idx,
                                ops,
                            });
                        }
                        curve_aborted = true;
                        break;
                    }
                }
            }
            pt = mont_ladder(pt, chunk, a24, m, &mut ops);
        }
        if curve_aborted {
            continue;
        }

        // End of Stage 1 check & normalization for Stage 2
        let q_norm = match mod_inv_or_gcd_c(pt.z, m, &mut ops) {
            Ok(inv) => MontPoint {
                x: mod_mul_c(pt.x, inv, m, &mut ops),
                z: 1,
            },
            Err(g) => {
                if g > 1 && g < m {
                    return Some(EcmFactorResult {
                        factor: g,
                        stage_hit: 1,
                        curves_tried: curve_idx,
                        ops,
                    });
                }
                continue;
            }
        };

        if stage2_primes.is_empty() {
            continue;
        }

        // Stage 2: Baby-Step Giant-Step prime-difference accumulation
        // Compute baby steps [d]Q for d in 1..=(D/2) with gcd(d, D) == 1, plus [D]Q.
        let mut baby_pts: Vec<(u64, MontPoint)> = Vec::with_capacity(baby_offsets.len());
        let q2 = mont_x_dbl(q_norm, a24, m, &mut ops);
        let q_d = if d_step == 6 {
            baby_pts.push((1, q_norm));
            let q3 = mont_x_add(q2, q_norm, q_norm, m, &mut ops);
            mont_x_dbl(q3, a24, m, &mut ops)
        } else if d_step == 30 {
            let q3 = mont_x_add(q2, q_norm, q_norm, m, &mut ops);
            let q4 = mont_x_dbl(q2, a24, m, &mut ops);
            let q5 = mont_x_add(q3, q2, q_norm, m, &mut ops);
            let q6 = mont_x_dbl(q3, a24, m, &mut ops);
            let q7 = mont_x_add(q4, q3, q_norm, m, &mut ops);
            let q11 = mont_x_add(q6, q5, q_norm, m, &mut ops);
            let q13 = mont_x_add(q7, q6, q_norm, m, &mut ops);
            let q15 = mont_x_add(q11, q4, q7, m, &mut ops);
            let q30 = mont_x_dbl(q15, a24, m, &mut ops);
            baby_pts.push((1, q_norm));
            baby_pts.push((7, q7));
            baby_pts.push((11, q11));
            baby_pts.push((13, q13));
            q30
        } else {
            // General fallback for arbitrary even d_step
            for &d in &baby_offsets {
                let pd = mont_ladder(q_norm, u128::from(d), a24, m, &mut ops);
                baby_pts.push((d, pd));
            }
            mont_ladder(q_norm, u128::from(d_step), a24, m, &mut ops)
        };

        // Giant steps [k * D]Q covering [k_min..=k_max]
        let k_min = (stage2_primes[0] + d_step / 2) / d_step;
        let k_max = (*stage2_primes.last().unwrap() + d_step / 2) / d_step;
        let mut giant_pts: Vec<(u64, MontPoint)> = Vec::with_capacity((k_max - k_min + 1) as usize);
        if k_min <= k_max {
            let mut g_prev = if k_min > 1 {
                mont_ladder(q_d, u128::from(k_min - 1), a24, m, &mut ops)
            } else {
                MontPoint { x: 1, z: 0 }
            };
            let mut g_cur = mont_ladder(q_d, u128::from(k_min), a24, m, &mut ops);
            giant_pts.push((k_min, g_cur));
            for k in (k_min + 1)..=k_max {
                let g_next = if k == 2 {
                    mont_x_dbl(q_d, a24, m, &mut ops)
                } else {
                    mont_x_add(g_cur, q_d, g_prev, m, &mut ops)
                };
                g_prev = g_cur;
                g_cur = g_next;
                giant_pts.push((k, g_cur));
            }
        }

        // Batch-normalize baby and giant Z coordinates so each Stage-2 prime costs 1 mod_mul!
        let mut all_zs = Vec::with_capacity(baby_pts.len() + giant_pts.len());
        for &(_, p) in &baby_pts {
            all_zs.push(p.z);
        }
        for &(_, p) in &giant_pts {
            all_zs.push(p.z);
        }
        let invs = match mont_batch_inv(&all_zs, m, &mut ops) {
            Ok(v) => v,
            Err(g) => {
                if g > 1 && g < m {
                    return Some(EcmFactorResult {
                        factor: g,
                        stage_hit: 2,
                        curves_tried: curve_idx,
                        ops,
                    });
                }
                continue;
            }
        };

        let mut baby_x: Vec<(u64, u64)> = Vec::with_capacity(baby_pts.len());
        for (i, &(d, p)) in baby_pts.iter().enumerate() {
            let x = if p.z == 1 {
                p.x
            } else {
                mod_mul_c(p.x, invs[i], m, &mut ops)
            };
            baby_x.push((d, x));
        }
        let offset = baby_pts.len();
        let mut giant_x: Vec<u64> = Vec::with_capacity(giant_pts.len());
        for (i, &(_, p)) in giant_pts.iter().enumerate() {
            let x = mod_mul_c(p.x, invs[offset + i], m, &mut ops);
            giant_x.push(x);
        }

        // Accumulate (x_{kD} - x_d) mod M over all Stage-2 primes
        let mut acc = 1u64;
        for &r in &stage2_primes {
            let k = (r + d_step / 2) / d_step;
            let d = (k * d_step).abs_diff(r);
            if k < k_min || k > k_max {
                continue;
            }
            let gx = giant_x[(k - k_min) as usize];
            if let Some(&(_, bx)) = baby_x.iter().find(|&&(bd, _)| bd == d) {
                let diff_x = mod_sub(gx, bx, m);
                acc = mod_mul_c(acc, diff_x, m, &mut ops);
            }
        }
        let g = gcd_u64_c(acc, m, &mut ops);
        if g > 1 && g < m {
            return Some(EcmFactorResult {
                factor: g,
                stage_hit: 2,
                curves_tried: curve_idx,
                ops,
            });
        } else if g == m {
            // Backtrack prime by prime on simultaneous hit
            for &r in &stage2_primes {
                let k = (r + d_step / 2) / d_step;
                let d = (k * d_step).abs_diff(r);
                if k < k_min || k > k_max {
                    continue;
                }
                let gx = giant_x[(k - k_min) as usize];
                if let Some(&(_, bx)) = baby_x.iter().find(|&&(bd, _)| bd == d) {
                    let diff_x = mod_sub(gx, bx, m);
                    let gp = gcd_u64_c(diff_x, m, &mut ops);
                    if gp > 1 && gp < m {
                        return Some(EcmFactorResult {
                            factor: gp,
                            stage_hit: 2,
                            curves_tried: curve_idx,
                            ops,
                        });
                    }
                }
            }
        }
    }
    None
}

#[derive(Clone, Debug)]
pub struct RhoFactorResult {
    pub factor: u64,
    pub steps: u64,
    pub ops: OpCounter,
}

/// Brent's cycle-finding Pollard-rho integer factorization with batched product gcd.
pub fn pollard_rho_brent(
    m: u64,
    batch_gcd: u64,
    rng: &mut SplitMix64,
) -> Option<RhoFactorResult> {
    let mut ops = OpCounter::default();
    if m.is_multiple_of(2) {
        return Some(RhoFactorResult {
            factor: 2,
            steps: 0,
            ops,
        });
    }
    let mut total_steps = 0u64;
    for _attempt in 0..64 {
        let c = rng.gen_range(1, m - 1);
        let mut y = rng.gen_range(2, m - 1);
        let mut r = 1u64;
        let mut q = 1u64;
        let mut g = 1u64;
        let mut x = y;
        let mut ys = y;

        while g == 1 {
            x = y;
            for _ in 0..r {
                y = mod_add(mod_mul_c(y, y, m, &mut ops), c, m);
                total_steps += 1;
            }
            let mut k = 0u64;
            while k < r && g == 1 {
                ys = y;
                let lim = batch_gcd.min(r - k);
                for _ in 0..lim {
                    y = mod_add(mod_mul_c(y, y, m, &mut ops), c, m);
                    total_steps += 1;
                    let diff = x.abs_diff(y);
                    q = mod_mul_c(q, diff, m, &mut ops);
                }
                g = gcd_u64_c(q, m, &mut ops);
                k += lim;
            }
            r <<= 1;
        }
        if g == m {
            loop {
                ys = mod_add(mod_mul_c(ys, ys, m, &mut ops), c, m);
                total_steps += 1;
                let diff = x.abs_diff(ys);
                g = gcd_u64_c(diff, m, &mut ops);
                if g > 1 {
                    break;
                }
            }
        }
        if g > 1 && g < m {
            return Some(RhoFactorResult {
                factor: g,
                steps: total_steps,
                ops,
            });
        }
    }
    None
}

#[derive(Clone, Debug)]
pub struct Pm1FactorResult {
    pub factor: Option<u64>,
    pub stage_hit: u8,
    pub ops: OpCounter,
}

/// Pollard p - 1 factoring (Stage 1 up to B1 + Stage 2 up to B2).
pub fn pollard_pm1(m: u64, b1: u64, b2: u64) -> Pm1FactorResult {
    let mut ops = OpCounter::default();
    if m.is_multiple_of(2) {
        return Pm1FactorResult {
            factor: Some(2),
            stage_hit: 0,
            ops,
        };
    }
    let mut a = 2u64 % m;
    for p in primes_up_to(b1) {
        let mut pe = p;
        while pe.saturating_mul(p) <= b1 {
            pe *= p;
        }
        a = mod_pow_c(a, pe, m, &mut ops);
    }
    let g1 = gcd_u64_c(mod_sub(a, 1, m), m, &mut ops);
    if g1 > 1 && g1 < m {
        return Pm1FactorResult {
            factor: Some(g1),
            stage_hit: 1,
            ops,
        };
    }
    if g1 == m {
        return Pm1FactorResult {
            factor: None,
            stage_hit: 0,
            ops,
        };
    }
    // Stage 2
    let s2_primes: Vec<u64> = primes_up_to(b2).into_iter().filter(|&p| p > b1).collect();
    if s2_primes.is_empty() {
        return Pm1FactorResult {
            factor: None,
            stage_hit: 0,
            ops,
        };
    }
    let mut cur = mod_pow_c(a, s2_primes[0], m, &mut ops);
    let mut acc = mod_sub(cur, 1, m);
    let mut step_cache: HashMap<u64, u64> = HashMap::new();
    for win in s2_primes.windows(2) {
        let diff = win[1] - win[0];
        let mult = if let Some(&v) = step_cache.get(&diff) {
            v
        } else {
            let v = mod_pow_c(a, diff, m, &mut ops);
            step_cache.insert(diff, v);
            v
        };
        cur = mod_mul_c(cur, mult, m, &mut ops);
        acc = mod_mul_c(acc, mod_sub(cur, 1, m), m, &mut ops);
    }
    let g2 = gcd_u64_c(acc, m, &mut ops);
    if g2 > 1 && g2 < m {
        return Pm1FactorResult {
            factor: Some(g2),
            stage_hit: 2,
            ops,
        };
    }
    Pm1FactorResult {
        factor: None,
        stage_hit: 0,
        ops,
    }
}

// ============================================================================
// 3. Short-Weierstrass Elliptic Curves over F_p & Shanks-Mestre Point Counting
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Infinity,
    Affine(u64, u64),
}

impl CurveFp {
    pub fn is_nonsingular(&self) -> bool {
        let p = self.p;
        let a3 = mod_mul(mod_mul(self.a, self.a, p), self.a, p);
        let b2 = mod_mul(self.b, self.b, p);
        let disc = mod_add(mod_mul(4 % p, a3, p), mod_mul(27 % p, b2, p), p);
        disc != 0
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let p = self.p;
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        mod_add(mod_add(x3, mod_mul(self.a, x, p), p), self.b, p)
    }

    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Infinity => true,
            EcPoint::Affine(x, y) => mod_mul(y, y, self.p) == self.rhs(x),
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
        match pt {
            EcPoint::Infinity => EcPoint::Infinity,
            EcPoint::Affine(x, y) => {
                if y == 0 {
                    return EcPoint::Infinity;
                }
                let p = self.p;
                let num = mod_add(mod_mul(3 % p, mod_mul(x, x, p), p), self.a, p);
                let den = mod_add(y, y, p);
                let inv = mod_inv_or_gcd(den, p).expect("prime field");
                let lam = mod_mul(num, inv, p);
                let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x, x, p), p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x, x3, p), p), y, p);
                EcPoint::Affine(x3, y3)
            }
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Infinity, q) => q,
            (q, EcPoint::Infinity) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 && y1 != 0 {
                        return self.double(p1);
                    }
                    return EcPoint::Infinity;
                }
                let p = self.p;
                let num = mod_sub(y2, y1, p);
                let den = mod_sub(x2, x1, p);
                let inv = mod_inv_or_gcd(den, p).expect("prime field");
                let lam = mod_mul(num, inv, p);
                let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                EcPoint::Affine(x3, y3)
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: EcPoint) -> EcPoint {
        let mut acc = EcPoint::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base);
            }
        }
        acc
    }

    pub fn scalar_mul_counted(&self, mut k: u64, mut base: EcPoint, ec_ops: &mut u64) -> EcPoint {
        let mut acc = EcPoint::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                if acc != EcPoint::Infinity && base != EcPoint::Infinity {
                    *ec_ops += 1;
                }
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                if base != EcPoint::Infinity {
                    *ec_ops += 1;
                }
                base = self.double(base);
            }
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> EcPoint {
        loop {
            let x = rng.gen_range(0, self.p);
            let rhs = self.rhs(x);
            if let Some(y) = sqrt_mod_p(rhs, self.p) {
                let y = if (rng.next_u64() & 1) == 1 && y != 0 {
                    self.p - y
                } else {
                    y
                };
                return EcPoint::Affine(x, y);
            }
        }
    }

    pub fn quadratic_twist(&self) -> CurveFp {
        let mut d = 2u64;
        while legendre(d, self.p) != -1 {
            d += 1;
        }
        let d2 = mod_mul(d, d, self.p);
        let d3 = mod_mul(d2, d, self.p);
        CurveFp {
            p: self.p,
            a: mod_mul(self.a, d2, self.p),
            b: mod_mul(self.b, d3, self.p),
        }
    }

    /// Exact point count via Legendre symbol summation (for small p unit-test cross-checks).
    pub fn count_points_naive(&self) -> u64 {
        let mut total: i64 = (self.p as i64) + 1;
        for x in 0..self.p {
            total += i64::from(legendre(self.rhs(x), self.p));
        }
        total as u64
    }

    /// Exact point count via Shanks-Mestre BSGS on E and its quadratic twist E^t.
    pub fn count_points_mestre(&self, rng: &mut SplitMix64) -> u64 {
        let p = self.p;
        if p < 500 {
            return self.count_points_naive();
        }
        let h = 2 * isqrt_u64(p);
        let lo = (p + 1).saturating_sub(h);
        let hi = p + 1 + h;
        let twist = self.quadratic_twist();

        // Find all candidate orders in [lo, hi] using a random point on E
        let p0 = self.random_point(rng);
        let mut candidates = bsgs_candidates_in_interval(self, p0, lo, hi);
        if candidates.len() == 1 {
            return candidates[0];
        }

        // Filter candidates with additional random points alternating E and twist E^t
        for step in 0..64 {
            if step % 2 == 0 {
                let pt = self.random_point(rng);
                candidates.retain(|&n| self.scalar_mul(n, pt) == EcPoint::Infinity);
            } else {
                let pt = twist.random_point(rng);
                candidates.retain(|&n| twist.scalar_mul(2 * p + 2 - n, pt) == EcPoint::Infinity);
            }
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        // Fallback: if still > 1 (extremely rare small-exponent non-cyclic group at small p),
        // use BSGS on twist and intersect.
        let pt = twist.random_point(rng);
        let twist_cands = bsgs_candidates_in_interval(&twist, pt, lo, hi);
        let mut inter: Vec<u64> = candidates
            .into_iter()
            .filter(|&n| twist_cands.contains(&(2 * p + 2 - n)))
            .collect();
        inter.sort_unstable();
        inter.dedup();
        if inter.len() == 1 {
            return inter[0];
        }
        self.count_points_naive()
    }

    pub fn point_order(&self, pt: EcPoint, group_order: u64, factors: &[(u64, u32)]) -> u64 {
        let mut ord = group_order;
        for &(q, e) in factors {
            for _ in 0..e {
                if ord.is_multiple_of(q) && self.scalar_mul(ord / q, pt) == EcPoint::Infinity {
                    ord /= q;
                } else {
                    break;
                }
            }
        }
        ord
    }
}

fn bsgs_candidates_in_interval(curve: &CurveFp, pt: EcPoint, lo: u64, hi: u64) -> Vec<u64> {
    let span = hi - lo + 1;
    let m = isqrt_u64(span) + 1;
    let mut table: HashMap<EcPoint, Vec<u64>> = HashMap::with_capacity(m as usize + 1);
    let mut cur = EcPoint::Infinity;
    for j in 0..m {
        table.entry(cur).or_default().push(j);
        cur = curve.add(cur, pt);
    }
    let m_pt = cur; // [m]P
    let neg_m_pt = curve.neg(m_pt);
    let mut giant = curve.scalar_mul(lo, pt);
    // We want lo + i*m + j == n such that [n]P == O, i.e., [lo + i*m]P == [-j]P = [m-j]P?
    // Even simpler: [lo + i*m]P + [j]P == O <=> [j]P == -([lo + i*m]P)
    // Wait: if we step giant by +m_pt and lookup neg(giant), then [j]P == -([lo + i*m]P) => [lo + i*m + j]P == O!
    let _ = neg_m_pt;
    let mut cands = Vec::new();
    let mut i = 0u64;
    while lo + i * m <= hi {
        let target = curve.neg(giant);
        if let Some(js) = table.get(&target) {
            for &j in js {
                let n = lo + i * m + j;
                if n <= hi {
                    cands.push(n);
                }
            }
        }
        giant = curve.add(giant, m_pt);
        i += 1;
    }
    cands.sort_unstable();
    cands.dedup();
    cands
}

// ============================================================================
// 4. Univariate Polynomials over F_p[x], Cantor-Zassenhaus, & Kohel-Velu
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp {
    pub p: u64,
    pub coeffs: Vec<u64>, // ascending degree, trimmed
}

impl PolyFp {
    pub fn new(p: u64, mut coeffs: Vec<u64>) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { p, coeffs }
    }

    pub fn zero(p: u64) -> Self {
        Self {
            p,
            coeffs: Vec::new(),
        }
    }

    pub fn one(p: u64) -> Self {
        Self { p, coeffs: vec![1] }
    }

    pub fn x_poly(p: u64) -> Self {
        Self {
            p,
            coeffs: vec![0, 1],
        }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn deg(&self) -> usize {
        if self.coeffs.is_empty() {
            0
        } else {
            self.coeffs.len() - 1
        }
    }

    pub fn lead(&self) -> u64 {
        *self.coeffs.last().unwrap_or(&0)
    }

    pub fn monic(&self) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let inv = mod_inv_or_gcd(self.lead(), self.p).expect("prime field");
        let coeffs = self.coeffs.iter().map(|&c| mod_mul(c, inv, self.p)).collect();
        Self::new(self.p, coeffs)
    }

    pub fn add(&self, other: &Self) -> Self {
        let p = self.p;
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; len];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = *self.coeffs.get(i).unwrap_or(&0);
            let b = *other.coeffs.get(i).unwrap_or(&0);
            *slot = mod_add(a, b, p);
        }
        Self::new(p, out)
    }

    pub fn sub(&self, other: &Self) -> Self {
        let p = self.p;
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; len];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = *self.coeffs.get(i).unwrap_or(&0);
            let b = *other.coeffs.get(i).unwrap_or(&0);
            *slot = mod_sub(a, b, p);
        }
        Self::new(p, out)
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero(self.p);
        }
        let p = self.p;
        let mut out = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                out[i + j] = mod_add(out[i + j], mod_mul(a, b, p), p);
            }
        }
        Self::new(p, out)
    }

    pub fn div_rem(&self, divisor: &Self) -> (Self, Self) {
        assert!(!divisor.is_zero());
        let p = self.p;
        let mut rem = self.coeffs.clone();
        let d_deg = divisor.deg();
        if self.is_zero() || self.deg() < d_deg {
            return (Self::zero(p), self.clone());
        }
        let inv_lead = mod_inv_or_gcd(divisor.lead(), p).expect("prime field");
        let mut quot = vec![0u64; self.deg() - d_deg + 1];
        for i in (d_deg..self.coeffs.len()).rev() {
            let c = rem[i];
            if c == 0 {
                continue;
            }
            let factor = mod_mul(c, inv_lead, p);
            quot[i - d_deg] = factor;
            for j in 0..=d_deg {
                let sub = mod_mul(factor, divisor.coeffs[j], p);
                rem[i - d_deg + j] = mod_sub(rem[i - d_deg + j], sub, p);
            }
        }
        (Self::new(p, quot), Self::new(p, rem))
    }

    pub fn gcd(&self, other: &Self) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b);
            a = b;
            b = r;
        }
        a.monic()
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self) -> Self {
        let mut res = Self::one(self.p);
        let (_, mut base) = self.div_rem(modulus);
        while exp > 0 {
            if exp & 1 == 1 {
                let (_, r) = res.mul(&base).div_rem(modulus);
                res = r;
            }
            exp >>= 1;
            if exp > 0 {
                let (_, r) = base.mul(&base).div_rem(modulus);
                base = r;
            }
        }
        res
    }

    pub fn pow_mod_u128(&self, mut exp: u128, modulus: &Self) -> Self {
        let mut res = Self::one(self.p);
        let (_, mut base) = self.div_rem(modulus);
        while exp > 0 {
            if exp & 1 == 1 {
                let (_, r) = res.mul(&base).div_rem(modulus);
                res = r;
            }
            exp >>= 1;
            if exp > 0 {
                let (_, r) = base.mul(&base).div_rem(modulus);
                base = r;
            }
        }
        res
    }

    pub fn deriv(&self) -> Self {
        if self.coeffs.len() <= 1 {
            return Self::zero(self.p);
        }
        let mut out = Vec::with_capacity(self.coeffs.len() - 1);
        for (i, &c) in self.coeffs.iter().enumerate().skip(1) {
            out.push(mod_mul(c, (i as u64) % self.p, self.p));
        }
        Self::new(self.p, out)
    }

    pub fn eval(&self, x: u64) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = mod_add(mod_mul(acc, x, self.p), c, self.p);
        }
        acc
    }
}

/// Irreducible factorization of `f(x)` over F_p[x] collecting all factors of degree <= `max_deg`.
pub fn factor_poly_fp_up_to_deg(f: &PolyFp, max_deg: usize, rng: &mut SplitMix64) -> Vec<PolyFp> {
    let p = f.p;
    let mut rem = f.monic();
    if rem.is_zero() || rem.deg() == 0 {
        return Vec::new();
    }
    let df = rem.deriv();
    let g = rem.gcd(&df);
    if g.deg() > 0 {
        let (q, _) = rem.div_rem(&g);
        let mut sqfree_parts = factor_poly_fp_up_to_deg(&q, max_deg, rng);
        sqfree_parts.extend(factor_poly_fp_up_to_deg(&g, max_deg, rng));
        return sqfree_parts;
    }

    let x_poly = PolyFp::x_poly(p);
    let mut h = x_poly.clone();
    let mut factors = Vec::new();
    let mut d = 1usize;
    while d <= max_deg && rem.deg() >= 2 * d {
        h = h.pow_mod(p, &rem);
        let diff = h.sub(&x_poly);
        let gd = diff.gcd(&rem);
        if gd.deg() > 0 {
            let split = edf_cantor_zassenhaus(&gd, d, rng);
            factors.extend(split);
            let (q, _) = rem.div_rem(&gd);
            rem = q.monic();
            if rem.deg() == 0 {
                break;
            }
            let (_, h_red) = h.div_rem(&rem);
            h = h_red;
        }
        d += 1;
    }
    if rem.deg() > 0 && rem.deg() <= max_deg {
        factors.push(rem.monic());
    }
    factors
}

fn edf_cantor_zassenhaus(f: &PolyFp, d: usize, rng: &mut SplitMix64) -> Vec<PolyFp> {
    let p = f.p;
    if f.deg() == d {
        return vec![f.monic()];
    }
    let mut work = vec![f.monic()];
    let mut out = Vec::new();
    // Compute exponent (p^d - 1) / 2 in u128 (for p <= 2^25 and d <= 3, p^3 <= 2^75 < 2^128)
    let mut pd: u128 = 1;
    for _ in 0..d {
        pd *= u128::from(p);
    }
    let exp = (pd - 1) / 2;
    while let Some(cur) = work.pop() {
        if cur.deg() == d {
            out.push(cur);
            continue;
        }
        loop {
            let deg_a = (rng.next_u64() as usize % cur.deg()).max(1);
            let mut coeffs = Vec::with_capacity(deg_a + 1);
            for _ in 0..deg_a {
                coeffs.push(rng.gen_range(0, p));
            }
            coeffs.push(1);
            let a = PolyFp::new(p, coeffs);
            let g1 = a.gcd(&cur);
            if g1.deg() > 0 && g1.deg() < cur.deg() {
                let (q, _) = cur.div_rem(&g1);
                work.push(g1.monic());
                work.push(q.monic());
                break;
            }
            let ap = a.pow_mod_u128(exp, &cur).sub(&PolyFp::one(p));
            let g2 = ap.gcd(&cur);
            if g2.deg() > 0 && g2.deg() < cur.deg() {
                let (q, _) = cur.div_rem(&g2);
                work.push(g2.monic());
                work.push(q.monic());
                break;
            }
        }
    }
    out
}

/// Exact ell-th division polynomial psi_ell(x) in F_p[x] for ell in {3, 5, 7}.
pub fn division_poly(curve: &CurveFp, ell: u64) -> PolyFp {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let a2 = mod_mul(a, a, p);
    let a3 = mod_mul(a2, a, p);
    let b2 = mod_mul(b, b, p);
    let ab = mod_mul(a, b, p);

    // g(x) = 4 (x^3 + a x + b)
    let g = PolyFp::new(
        p,
        vec![
            mod_mul(4 % p, b, p),
            mod_mul(4 % p, a, p),
            0,
            4 % p,
        ],
    );
    // u3 = 3 x^4 + 6 a x^2 + 12 b x - a^2
    let u3 = PolyFp::new(
        p,
        vec![
            mod_sub(0, a2, p),
            mod_mul(12 % p, b, p),
            mod_mul(6 % p, a, p),
            0,
            3 % p,
        ],
    );
    if ell == 3 {
        return u3;
    }
    // u4 = 2 (x^6 + 5 a x^4 + 20 b x^3 - 5 a^2 x^2 - 4 a b x - 8 b^2 - a^3)
    let c0 = mod_sub(0, mod_add(mod_mul(8 % p, b2, p), a3, p), p);
    let c1 = mod_sub(0, mod_mul(4 % p, ab, p), p);
    let c2 = mod_sub(0, mod_mul(5 % p, a2, p), p);
    let c3 = mod_mul(20 % p, b, p);
    let c4 = mod_mul(5 % p, a, p);
    let u4 = PolyFp::new(
        p,
        vec![
            mod_mul(2 % p, c0, p),
            mod_mul(2 % p, c1, p),
            mod_mul(2 % p, c2, p),
            mod_mul(2 % p, c3, p),
            mod_mul(2 % p, c4, p),
            0,
            2 % p,
        ],
    );
    let g2 = g.mul(&g);
    let u3_3 = u3.mul(&u3).mul(&u3);
    // u5 = g^2 * u4 - u3^3
    let u5 = g2.mul(&u4).sub(&u3_3);
    if ell == 5 {
        return u5;
    }
    if ell == 7 {
        // u7 = u5 * u3^3 - g^2 * u4^3
        let u4_3 = u4.mul(&u4).mul(&u4);
        return u5.mul(&u3_3).sub(&g2.mul(&u4_3));
    }
    panic!("unsupported ell={ell}");
}

#[derive(Clone, Debug)]
pub struct VeluIsogeny {
    pub ell: u64,
    pub kernel_poly: PolyFp,
    pub domain: CurveFp,
    pub codomain: CurveFp,
    pub p1: u64,
    pub d: usize,
}

impl VeluIsogeny {
    /// Construct Kohel-Velu codomain curve from a candidate monic degree-(ell-1)/2 kernel polynomial h(x).
    pub fn from_kernel(domain: CurveFp, ell: u64, kernel_poly: PolyFp) -> Option<Self> {
        let p = domain.p;
        let d = ((ell - 1) / 2) as usize;
        if kernel_poly.deg() != d {
            return None;
        }
        let h = kernel_poly.monic();
        // Elementary symmetric polynomials e1, e2, e3 from h(x) = x^d - e1 x^{d-1} + e2 x^{d-2} - e3 x^{d-3} + ...
        let e1 = if d >= 1 {
            mod_sub(0, h.coeffs[d - 1], p)
        } else {
            0
        };
        let e2 = if d >= 2 { h.coeffs[d - 2] } else { 0 };
        let e3 = if d >= 3 {
            mod_sub(0, h.coeffs[d - 3], p)
        } else {
            0
        };
        // Power sums p1, p2, p3 via Newton's identities
        let p1 = e1;
        let p2 = mod_sub(mod_mul(e1, e1, p), mod_mul(2 % p, e2, p), p);
        let e1_3 = mod_mul(mod_mul(e1, e1, p), e1, p);
        let p3 = mod_add(
            mod_sub(e1_3, mod_mul(3 % p, mod_mul(e1, e2, p), p), p),
            mod_mul(3 % p, e3, p),
            p,
        );
        // Kohel-Velu: v = 6 p2 + 2 a d, w = 10 p3 + 6 a p1 + 4 b d
        let d_mod = (d as u64) % p;
        let v = mod_add(
            mod_mul(6 % p, p2, p),
            mod_mul(mod_mul(2 % p, domain.a, p), d_mod, p),
            p,
        );
        let w = mod_add(
            mod_add(
                mod_mul(10 % p, p3, p),
                mod_mul(mod_mul(6 % p, domain.a, p), p1, p),
                p,
            ),
            mod_mul(mod_mul(4 % p, domain.b, p), d_mod, p),
            p,
        );
        let codomain = CurveFp {
            p,
            a: mod_sub(domain.a, mod_mul(5 % p, v, p), p),
            b: mod_sub(domain.b, mod_mul(7 % p, w, p), p),
        };
        if !codomain.is_nonsingular() {
            return None;
        }
        Some(Self {
            ell,
            kernel_poly: h,
            domain,
            codomain,
            p1,
            d,
        })
    }

    /// Evaluate the explicit rational map phi: E(F_p) -> E'(F_p).
    pub fn eval(&self, pt: EcPoint) -> EcPoint {
        let (x, y) = match pt {
            EcPoint::Infinity => return EcPoint::Infinity,
            EcPoint::Affine(x, y) => (x, y),
        };
        let p = self.domain.p;
        let h0 = self.kernel_poly.eval(x);
        if h0 == 0 {
            return EcPoint::Infinity;
        }
        let h_d1 = self.kernel_poly.deriv();
        let h_d2 = h_d1.deriv();
        let h_d3 = h_d2.deriv();
        let h1 = h_d1.eval(x);
        let h2 = h_d2.eval(x);
        let h3 = h_d3.eval(x);

        let inv_h0 = mod_inv_or_gcd(h0, p).expect("prime field");
        let inv_h0_2 = mod_mul(inv_h0, inv_h0, p);
        let inv_h0_3 = mod_mul(inv_h0_2, inv_h0, p);

        let f = self.domain.rhs(x);
        let f1 = mod_add(mod_mul(3 % p, mod_mul(x, x, p), p), self.domain.a, p);
        let f2 = mod_mul(6 % p, x, p);

        let r1 = mod_mul(h1, inv_h0, p);
        let h1_sq = mod_mul(h1, h1, p);
        let r2 = mod_mul(mod_sub(h1_sq, mod_mul(h0, h2, p), p), inv_h0_2, p);
        // r2' = (3 h0 h1 h2 - h0^2 h3 - 2 h1^3) / h0^3
        let term1 = mod_mul(3 % p, mod_mul(mod_mul(h0, h1, p), h2, p), p);
        let term2 = mod_mul(mod_mul(h0, h0, p), h3, p);
        let term3 = mod_mul(2 % p, mod_mul(h1_sq, h1, p), p);
        let r2_p = mod_mul(mod_sub(mod_sub(term1, term2, p), term3, p), inv_h0_3, p);

        let two_d_plus_1 = (2 * self.d as u64 + 1) % p;
        // x' = (2d+1) x - 2 p1 - 2 f1 r1 + 4 f r2
        let mut x_out = mod_mul(two_d_plus_1, x, p);
        x_out = mod_sub(x_out, mod_mul(2 % p, self.p1, p), p);
        x_out = mod_sub(x_out, mod_mul(2 % p, mod_mul(f1, r1, p), p), p);
        x_out = mod_add(x_out, mod_mul(4 % p, mod_mul(f, r2, p), p), p);

        // dx'/dx = (2d+1) - 2 f2 r1 + 6 f1 r2 + 4 f r2'
        let mut dx = two_d_plus_1;
        dx = mod_sub(dx, mod_mul(2 % p, mod_mul(f2, r1, p), p), p);
        dx = mod_add(dx, mod_mul(6 % p, mod_mul(f1, r2, p), p), p);
        dx = mod_add(dx, mod_mul(4 % p, mod_mul(f, r2_p, p), p), p);

        let y_out = mod_mul(y, dx, p);
        EcPoint::Affine(x_out, y_out)
    }

    pub fn verify_homomorphism(&self, test_pts: &[EcPoint]) -> bool {
        for &pt in test_pts {
            let img = self.eval(pt);
            if !self.codomain.is_on_curve(img) {
                return false;
            }
        }
        for pair in test_pts.chunks(2) {
            if pair.len() == 2 {
                let lhs = self.eval(self.domain.add(pair[0], pair[1]));
                let rhs = self.codomain.add(self.eval(pair[0]), self.eval(pair[1]));
                if lhs != rhs {
                    return false;
                }
            }
        }
        true
    }
}

pub fn is_elkies_split(p: u64, group_order: u64, ell: u64) -> bool {
    let t = (i128::from(p) + 1 - i128::from(group_order)).rem_euclid(i128::from(ell)) as u64;
    let p_mod = p % ell;
    let disc = mod_sub(mod_mul(t, t, ell), mod_mul(4 % ell, p_mod, ell), ell);
    disc == 0 || legendre(disc, ell) == 1
}

/// Find all F_p-rational ell-isogenies from `domain` for ell in {3, 5, 7}.
pub fn find_velu_isogenies(
    domain: CurveFp,
    ell: u64,
    check_pts: usize,
    rng: &mut SplitMix64,
) -> Vec<VeluIsogeny> {
    let d = ((ell - 1) / 2) as usize;
    let psi = division_poly(&domain, ell);
    let irreds = factor_poly_fp_up_to_deg(&psi, d, rng);

    // Collect all candidate monic products of irreducible factors with total degree == d
    let mut candidates = Vec::new();
    let n = irreds.len();
    if d == 1 {
        for f in &irreds {
            if f.deg() == 1 {
                candidates.push(f.clone());
            }
        }
    } else if d == 2 {
        for f in &irreds {
            if f.deg() == 2 {
                candidates.push(f.clone());
            }
        }
        let linears: Vec<&PolyFp> = irreds.iter().filter(|f| f.deg() == 1).collect();
        for i in 0..linears.len() {
            for j in (i + 1)..linears.len() {
                candidates.push(linears[i].mul(linears[j]).monic());
            }
        }
    } else if d == 3 {
        for f in &irreds {
            if f.deg() == 3 {
                candidates.push(f.clone());
            }
        }
        let linears: Vec<&PolyFp> = irreds.iter().filter(|f| f.deg() == 1).collect();
        let quads: Vec<&PolyFp> = irreds.iter().filter(|f| f.deg() == 2).collect();
        for l in &linears {
            for q in &quads {
                candidates.push(l.mul(q).monic());
            }
        }
        for i in 0..linears.len() {
            for j in (i + 1)..linears.len() {
                for k in (j + 1)..linears.len() {
                    candidates.push(linears[i].mul(linears[j]).mul(linears[k]).monic());
                }
            }
        }
    } else {
        let _ = n;
    }

    let test_pts: Vec<EcPoint> = (0..check_pts.max(4))
        .map(|_| domain.random_point(rng))
        .collect();

    let mut verified = Vec::new();
    for h in candidates {
        if let Some(iso) = VeluIsogeny::from_kernel(domain, ell, h) {
            if iso.verify_homomorphism(&test_pts) {
                verified.push(iso);
            }
        }
    }
    verified
}

// ============================================================================
// 5. Panel 3: Smooth-Curve Pohlig-Hellman vs Cold W=16 Pollard Rho
// ============================================================================

#[derive(Clone, Debug)]
pub struct DlpSolveResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub ec_ops: u64,
    pub peak_bytes: usize,
    pub restarts: u64,
}

/// Exact prime-power Pohlig-Hellman DLP solver with BSGS in each prime-order subgroup.
pub fn pohlig_hellman_solve(
    curve: &CurveFp,
    g: EcPoint,
    q_target: EcPoint,
    ord_g: u64,
) -> DlpSolveResult {
    let factors = factor_u64(ord_g);
    let mut ec_ops = 0u64;
    let mut peak_entries = 0usize;
    let mut rem_mod: Option<(u64, u64)> = None;

    for &(q, e) in &factors {
        let qe = q.pow(e);
        // Subgroup generator of exact prime order q
        let g0 = curve.scalar_mul_counted(ord_g / q, g, &mut ec_ops);
        // Build BSGS table of size m = isqrt(q) + 1
        let m = isqrt_u64(q) + 1;
        peak_entries = peak_entries.max(m as usize);
        let mut baby: HashMap<EcPoint, u64> = HashMap::with_capacity(m as usize + 1);
        let mut cur = EcPoint::Infinity;
        for j in 0..m {
            baby.insert(cur, j);
            if cur != EcPoint::Infinity && g0 != EcPoint::Infinity {
                ec_ops += 1;
            }
            cur = curve.add(cur, g0);
        }
        let neg_m_g0 = curve.neg(cur);

        let mut x_qe = 0u64;
        let mut q_pow = 1u64;
        let mut cur_q = q_target;
        let mut g_step = g;

        for _r in 0..e {
            let exp = ord_g / (q_pow * q);
            let h_r = curve.scalar_mul_counted(exp, cur_q, &mut ec_ops);
            // Solve d_r * g0 = h_r via BSGS
            let mut gamma = h_r;
            let mut digit = 0u64;
            for i in 0..=m {
                if let Some(&j) = baby.get(&gamma) {
                    digit = (i * m + j) % q;
                    break;
                }
                if gamma != EcPoint::Infinity && neg_m_g0 != EcPoint::Infinity {
                    ec_ops += 1;
                }
                gamma = curve.add(gamma, neg_m_g0);
            }
            x_qe += digit * q_pow;
            if digit > 0 {
                let sub_pt = curve.scalar_mul_counted(digit, g_step, &mut ec_ops);
                let neg_sub = curve.neg(sub_pt);
                if cur_q != EcPoint::Infinity && neg_sub != EcPoint::Infinity {
                    ec_ops += 1;
                }
                cur_q = curve.add(cur_q, neg_sub);
            }
            q_pow *= q;
            if q_pow < qe {
                g_step = curve.scalar_mul_counted(q, g_step, &mut ec_ops);
            }
        }

        rem_mod = match rem_mod {
            None => Some((x_qe % qe, qe)),
            Some((r1, m1)) => Some(crt_pair(r1, m1, x_qe % qe, qe)),
        };
    }

    let k_rec = rem_mod.map(|(r, _)| r).unwrap_or(0) % ord_g;
    let verified = curve.scalar_mul(k_rec, g) == q_target;
    let peak_bytes = peak_entries * (size_of::<EcPoint>() + size_of::<u64>() + 16);
    DlpSolveResult {
        k_recovered: k_rec,
        verified,
        ec_ops,
        peak_bytes,
        restarts: 0,
    }
}

#[derive(Clone, Copy)]
struct WalkStep {
    pt: EcPoint,
    a: u64,
    b: u64,
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: EcPoint,
    a: u64,
    b: u64,
}

/// Cold W=16 Teske r-adding Pollard rho with Floyd cycle detection (O(1) RAM).
/// Builds 16 independent full-range step points R_j = [a_j]G + [b_j]Q using a shared
/// 2^k doubling ladder in O(log N + W) EC ops, then runs Floyd tortoise-and-hare.
pub fn pollard_rho_w16_solve(
    curve: &CurveFp,
    g: EcPoint,
    q_target: EcPoint,
    order_n: u64,
    rng: &mut SplitMix64,
) -> DlpSolveResult {
    const W: usize = 16;
    let mut ec_ops = 0u64;
    let mut restarts = 0u64;
    let peak_bytes = W * size_of::<WalkStep>() + 2 * size_of::<WalkState>();

    let n_bits = (64 - order_n.leading_zeros()) as usize;
    let mut g_pows = Vec::with_capacity(n_bits);
    let mut q_pows = Vec::with_capacity(n_bits);
    let mut cur_g = g;
    let mut cur_q = q_target;
    for k in 0..n_bits {
        g_pows.push((cur_g, (1u64 << k) % order_n));
        q_pows.push((cur_q, (1u64 << k) % order_n));
        if k + 1 < n_bits {
            ec_ops += 2;
            cur_g = curve.double(cur_g);
            cur_q = curve.double(cur_q);
        }
    }

    loop {
        let mut steps = [WalkStep {
            pt: EcPoint::Infinity,
            a: 0,
            b: 0,
        }; W];
        for slot in &mut steps {
            loop {
                let i1 = (rng.next_u64() as usize) % n_bits;
                let i2 = (rng.next_u64() as usize) % n_bits;
                let i3 = (rng.next_u64() as usize) % n_bits;
                ec_ops += 2;
                let p1 = curve.add(g_pows[i1].0, g_pows[i2].0);
                let pt = curve.add(p1, q_pows[i3].0);
                if pt != EcPoint::Infinity {
                    let a = mod_add(g_pows[i1].1, g_pows[i2].1, order_n);
                    let b = q_pows[i3].1;
                    *slot = WalkStep { pt, a, b };
                    break;
                }
            }
        }

        let init_a = rng.gen_range(1, order_n);
        let init_b = rng.gen_range(1, order_n);
        let ip1 = curve.scalar_mul_counted(init_a, g, &mut ec_ops);
        let ip2 = curve.scalar_mul_counted(init_b, q_target, &mut ec_ops);
        ec_ops += 1;
        let init_pt = curve.add(ip1, ip2);

        let mut tort = WalkState {
            pt: init_pt,
            a: init_a,
            b: init_b,
        };
        let mut hare = tort;

        let step_once = |st: &mut WalkState, ops: &mut u64| {
            let idx = match st.pt {
                EcPoint::Infinity => 0,
                EcPoint::Affine(x, _) => (x as usize) & (W - 1),
            };
            let s = steps[idx];
            *ops += 1;
            st.pt = curve.add(st.pt, s.pt);
            st.a = mod_add(st.a, s.a, order_n);
            st.b = mod_add(st.b, s.b, order_n);
        };

        loop {
            step_once(&mut tort, &mut ec_ops);
            step_once(&mut hare, &mut ec_ops);
            step_once(&mut hare, &mut ec_ops);
            if tort.pt == hare.pt {
                let da = mod_sub(tort.a, hare.a, order_n);
                let db = mod_sub(hare.b, tort.b, order_n);
                if db != 0 {
                    if let Ok(inv_db) = mod_inv_or_gcd(db, order_n) {
                        let k_rec = mod_mul(da, inv_db, order_n);
                        if curve.scalar_mul(k_rec, g) == q_target {
                            return DlpSolveResult {
                                k_recovered: k_rec,
                                verified: true,
                                ec_ops,
                                peak_bytes,
                                restarts,
                            };
                        }
                    }
                }
                restarts += 1;
                break;
            }
        }
    }
}

// ============================================================================
// 6. OLS Regression & Statistical Helpers
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    const TABLE: [(usize, f64); 16] = [
        (1, 12.706),
        (2, 4.303),
        (3, 3.182),
        (4, 2.776),
        (5, 2.571),
        (6, 2.447),
        (8, 2.306),
        (10, 2.228),
        (12, 2.179),
        (14, 2.145),
        (16, 2.120),
        (20, 2.086),
        (30, 2.042),
        (40, 2.021),
        (60, 2.000),
        (120, 1.980),
    ];
    for &(d, t) in &TABLE {
        if df <= d {
            return t;
        }
    }
    1.960
}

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
        let e = y - (intercept + slope * x);
        sse += e * e;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n - 2;
    let se_slope = if sxx > 0.0 {
        ((sse / (df as f64)) / sxx).sqrt()
    } else {
        0.0
    };
    let t = t_crit_95(df);
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: slope - t * se_slope,
        ci95_hi: slope + t * se_slope,
        n,
    }
}

// ============================================================================
// 7. Instance Generators (Deterministic from SplitMix64)
// ============================================================================

pub fn gen_prime_in_range(lo: u64, hi_excl: u64, rng: &mut SplitMix64) -> u64 {
    loop {
        let cand = rng.gen_range(lo, hi_excl) | 1;
        if cand >= lo && cand < hi_excl && is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Generate a balanced semiprime M = q1 * q2 of exact `bits` bit-length with q_min/sqrt(M) in [min_r, max_r].
pub fn gen_balanced_semiprime(
    bits: u32,
    min_ratio: f64,
    max_ratio: f64,
    rng: &mut SplitMix64,
) -> (u64, u64, u64) {
    let m_lo = 1u64 << (bits - 1);
    let m_hi = (1u64 << bits) - 1;
    let sqrt_lo = (m_lo as f64).sqrt();
    let sqrt_hi = (m_hi as f64).sqrt();
    let q1_lo = (sqrt_lo * min_ratio).ceil() as u64;
    let q1_hi = (sqrt_hi * max_ratio).floor() as u64;
    loop {
        let q1 = gen_prime_in_range(q1_lo.max(5), q1_hi.max(q1_lo + 4), rng);
        let q2_lo = m_lo.div_ceil(q1).max(q1 + 2);
        let q2_hi = m_hi / q1;
        if q2_lo >= q2_hi {
            continue;
        }
        let q2 = gen_prime_in_range(q2_lo, q2_hi + 1, rng);
        if q1 == q2 {
            continue;
        }
        let m = q1 * q2;
        let ratio = (q1.min(q2) as f64) / (m as f64).sqrt();
        if m >= m_lo && m <= m_hi && ratio >= min_ratio && ratio <= max_ratio {
            return (m, q1.min(q2), q1.max(q2));
        }
    }
}

/// Generate a semiprime M = q1 * q2 where q1 - 1 is `smooth_bound`-powersmooth
/// (every prime power p^e || (q1 - 1) satisfies p^e <= smooth_bound) and q2 - 1 is not.
pub fn gen_pm1_smooth_semiprime(
    bits: u32,
    smooth_bound: u64,
    rng: &mut SplitMix64,
) -> (u64, u64, u64) {
    let half = bits / 2;
    let lo = 1u64 << (half - 1);
    let hi = 1u64 << half;
    let small_primes = primes_up_to(smooth_bound);
    let is_powersmooth = |n: u64, b: u64| -> bool {
        factor_u64(n)
            .into_iter()
            .all(|(p, e)| p.saturating_pow(e) <= b)
    };
    let q1 = loop {
        let mut prod = 2u64;
        for _ in 0..16 {
            if prod >= lo {
                break;
            }
            let p = small_primes[(rng.next_u64() as usize) % small_primes.len()];
            if let Some(next) = prod.checked_mul(p) {
                if next < hi && is_powersmooth(next, smooth_bound) {
                    prod = next;
                }
            }
        }
        let cand = prod + 1;
        if cand >= lo
            && cand < hi
            && is_prime_u64(cand)
            && is_powersmooth(cand - 1, smooth_bound)
        {
            break cand;
        }
    };
    let m_lo = 1u64 << (bits - 1);
    let m_hi = (1u64 << bits) - 1;
    let q2_lo = m_lo.div_ceil(q1).max(5);
    let q2_hi = m_hi / q1;
    let q2 = loop {
        let cand = gen_prime_in_range(q2_lo, q2_hi + 1, rng);
        if cand != q1 && !is_b_smooth(cand - 1, smooth_bound * 8) {
            break cand;
        }
    };
    (q1 * q2, q1, q2)
}

/// Generate a safe-prime semiprime M = q1 * q2 where BOTH q1 = 2*r1 + 1 and q2 = 2*r2 + 1 are safe primes.
pub fn gen_safe_prime_semiprime(bits: u32, rng: &mut SplitMix64) -> (u64, u64, u64) {
    let half = bits / 2;
    let lo = 1u64 << (half - 1);
    let hi = 1u64 << half;
    let gen_safe = |r_lo: u64, r_hi: u64, rng: &mut SplitMix64| -> u64 {
        loop {
            let r = gen_prime_in_range(r_lo, r_hi, rng);
            let q = 2 * r + 1;
            if is_prime_u64(q) {
                return q;
            }
        }
    };
    let q1 = gen_safe(lo / 2, hi / 2, rng);
    let m_lo = 1u64 << (bits - 1);
    let m_hi = (1u64 << bits) - 1;
    let q2_lo = m_lo.div_ceil(q1);
    let q2_hi = m_hi / q1;
    let q2 = loop {
        let cand = gen_safe((q2_lo / 2).max(5), (q2_hi / 2).max(q2_lo / 2 + 4), rng);
        if cand != q1 && q1 * cand >= m_lo && q1 * cand <= m_hi {
            break cand;
        }
    };
    (q1 * q2, q1.min(q2), q1.max(q2))
}

// ============================================================================
// 8. Minimal Zero-Dep SEEDS.json Parser
// ============================================================================

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub master_seed: u64,
    pub streams: BTreeMap<String, u64>,
    pub panel1_balanced_bits: Vec<u32>,
    pub panel1_control_bits: Vec<u32>,
    pub panel1_ecm_schedule: BTreeMap<u32, (u64, u64, u64)>,
    pub min_q_ratio_sqrt_m: f64,
    pub max_q_ratio_sqrt_m: f64,
    pub pm1_smooth_bound: u64,
    pub pm1_b1: u64,
    pub pm1_b2: u64,
    pub ecm_max_curves: u64,
    pub rho_batch_gcd: u64,
    pub timing_repeats: usize,
    pub panel2_prime_bits: Vec<u32>,
    pub hasse_census_curves_per_prime: usize,
    pub velu_primes: Vec<u64>,
    pub velu_hom_check_points: usize,
    pub non_transfer_max_smooth_pairs: usize,
    pub targets_per_curve: usize,
    pub rho_walk_width: usize,
}

fn find_key_value_slice<'a>(text: &'a str, key: &str) -> &'a str {
    let needle = format!("\"{key}\"");
    let idx = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[idx + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    rest[colon + 1..].trim_start()
}

fn parse_u64_key(text: &str, key: &str) -> u64 {
    let s = find_key_value_slice(text, key);
    let end = s
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(s.len());
    s[..end].parse::<u64>().expect("parse u64")
}

fn parse_f64_key(text: &str, key: &str) -> f64 {
    let s = find_key_value_slice(text, key);
    let end = s
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(s.len());
    s[..end].parse::<f64>().expect("parse f64")
}

fn parse_u64_array_key(text: &str, key: &str) -> Vec<u64> {
    let s = find_key_value_slice(text, key);
    assert!(s.starts_with('['));
    let close = s.find(']').expect("closing ]");
    s[1..close]
        .split(',')
        .map(|tok| tok.trim())
        .filter(|tok| !tok.is_empty())
        .map(|tok| tok.parse::<u64>().expect("parse array u64"))
        .collect()
}

fn parse_object_block<'a>(text: &'a str, key: &str) -> &'a str {
    let s = find_key_value_slice(text, key);
    assert!(s.starts_with('{'));
    let mut depth = 0i32;
    for (i, ch) in s.char_indices() {
        if ch == '{' {
            depth += 1;
        } else if ch == '}' {
            depth -= 1;
            if depth == 0 {
                return &s[1..i];
            }
        }
    }
    panic!("unclosed object for {key}");
}

impl SeedsConfig {
    pub fn from_json_str(text: &str) -> Self {
        let master_seed = parse_u64_key(text, "master_seed");
        let streams_blk = parse_object_block(text, "streams");
        let mut streams = BTreeMap::new();
        for line in streams_blk.split(',') {
            let line = line.trim();
            if line.is_empty() {
                continue;
            }
            let parts: Vec<&str> = line.split(':').collect();
            let k = parts[0].trim().trim_matches('"').to_string();
            let v = parts[1].trim().parse::<u64>().expect("stream seed");
            streams.insert(k, v);
        }

        let panel1_balanced_bits: Vec<u32> = parse_u64_array_key(text, "panel1_balanced_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect();
        let panel1_control_bits: Vec<u32> = parse_u64_array_key(text, "panel1_control_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect();

        let sched_blk = parse_object_block(text, "panel1_ecm_schedule");
        let mut panel1_ecm_schedule = BTreeMap::new();
        for line in sched_blk.lines() {
            let line = line.trim().trim_end_matches(',');
            if line.is_empty() {
                continue;
            }
            let colon = line.find(':').expect("schedule colon");
            let k = line[..colon]
                .trim()
                .trim_matches('"')
                .parse::<u32>()
                .expect("schedule bits");
            let arr_s = line[colon + 1..].trim();
            let inner = arr_s.trim_start_matches('[').trim_end_matches(']');
            let vals: Vec<u64> = inner
                .split(',')
                .map(|x| x.trim().parse::<u64>().expect("schedule val"))
                .collect();
            assert_eq!(vals.len(), 3);
            panel1_ecm_schedule.insert(k, (vals[0], vals[1], vals[2]));
        }

        let panel2_prime_bits: Vec<u32> = parse_u64_array_key(text, "panel2_prime_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect();

        Self {
            master_seed,
            streams,
            panel1_balanced_bits,
            panel1_control_bits,
            panel1_ecm_schedule,
            min_q_ratio_sqrt_m: parse_f64_key(text, "min_q_ratio_sqrt_m"),
            max_q_ratio_sqrt_m: parse_f64_key(text, "max_q_ratio_sqrt_m"),
            pm1_smooth_bound: parse_u64_key(text, "pm1_smooth_bound"),
            pm1_b1: parse_u64_key(text, "pm1_b1"),
            pm1_b2: parse_u64_key(text, "pm1_b2"),
            ecm_max_curves: parse_u64_key(text, "ecm_max_curves"),
            rho_batch_gcd: parse_u64_key(text, "rho_batch_gcd"),
            timing_repeats: parse_u64_key(text, "timing_repeats") as usize,
            panel2_prime_bits,
            hasse_census_curves_per_prime: parse_u64_key(text, "hasse_census_curves_per_prime")
                as usize,
            velu_primes: parse_u64_array_key(text, "velu_primes"),
            velu_hom_check_points: parse_u64_key(text, "velu_hom_check_points") as usize,
            non_transfer_max_smooth_pairs: parse_u64_key(text, "non_transfer_max_smooth_pairs")
                as usize,
            targets_per_curve: parse_u64_key(text, "targets_per_curve") as usize,
            rho_walk_width: parse_u64_key(text, "rho_walk_width") as usize,
        }
    }
}

// ============================================================================
// 9. Unit Tests (Strict Mathematical Verification)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_montgomery_ladder_matches_affine_weierstrass() {
        // Test Suyama curve mod prime p = 10007: compare projective x-only Montgomery ladder
        // against affine Montgomery curve B y^2 = x^3 + A x^2 + x transformed to short Weierstrass.
        let p = 10007u64;
        let sigma = 11u64;
        let mut ops = OpCounter::default();
        let u = mod_sub(mod_mul(sigma, sigma, p), 5, p);
        let v = mod_mul(4, sigma, p);
        let diff = mod_sub(v, u, p);
        let u3 = mod_mul(mod_mul(u, u, p), u, p);
        let v3 = mod_mul(mod_mul(v, v, p), v, p);
        let d3 = mod_mul(mod_mul(diff, diff, p), diff, p);
        let three_u_v = mod_add(mod_mul(3, u, p), v, p);
        let inv_4u3v = mod_inv_or_gcd(mod_mul(mod_mul(4, u3, p), v, p), p).unwrap();
        let a_plus_2 = mod_mul(mod_mul(d3, three_u_v, p), inv_4u3v, p);
        let cap_a = mod_sub(a_plus_2, 2, p);
        let a24 = mod_mul(a_plus_2, mod_inv_or_gcd(4, p).unwrap(), p);
        let x0 = mod_mul(u3, mod_inv_or_gcd(v3, p).unwrap(), p);

        // Compute B such that B * 1^2 = x0^3 + A x0^2 + x0 (so (x0, 1) lies on B y^2 = x^3 + A x^2 + x)
        let rhs0 = mod_add(
            mod_add(
                mod_mul(mod_mul(x0, x0, p), x0, p),
                mod_mul(cap_a, mod_mul(x0, x0, p), p),
                p,
            ),
            x0,
            p,
        );
        let cap_b = rhs0; // so y0 = 1 satisfies B * y0^2 = rhs0
        let inv_b = mod_inv_or_gcd(cap_b, p).unwrap();
        let inv_b2 = mod_mul(inv_b, inv_b, p);
        let inv_b3 = mod_mul(inv_b2, inv_b, p);
        let inv_3 = mod_inv_or_gcd(3, p).unwrap();
        let inv_3b = mod_mul(inv_3, inv_b, p);

        // Map B y^2 = x^3 + A x^2 + x -> Y^2 = X^3 + a X + b via X = x/B + A/(3B), Y = y/B
        let a_sq = mod_mul(cap_a, cap_a, p);
        let a_w = mod_mul(mod_sub(3, a_sq, p), mod_mul(inv_3, inv_b2, p), p);
        let a_cu = mod_mul(a_sq, cap_a, p);
        let inv_27 = mod_inv_or_gcd(27, p).unwrap();
        let b_w = mod_mul(
            mod_sub(mod_mul(2, a_cu, p), mod_mul(9, cap_a, p), p),
            mod_mul(inv_27, inv_b3, p),
            p,
        );
        let curve = CurveFp { p, a: a_w, b: b_w };
        let shift = mod_mul(cap_a, inv_3b, p);
        let wx0 = mod_add(mod_mul(x0, inv_b, p), shift, p);
        let wy0 = inv_b; // y0 = 1 => Y0 = 1/B
        let wpt = EcPoint::Affine(wx0, wy0);
        assert!(curve.is_on_curve(wpt));

        // Verify Suyama 12 | #E(F_p)
        let ord = curve.count_points_naive();
        assert_eq!(ord % 12, 0, "Suyama curve must have 12 | #E(F_p)");

        // Verify x-only Montgomery ladder matches affine Weierstrass [k]P for k = 1..=50
        let mp0 = MontPoint { x: x0, z: 1 };
        for k in 1u64..=50 {
            let mk = mont_ladder(mp0, u128::from(k), a24, p, &mut ops);
            let wk = curve.scalar_mul(k, wpt);
            match wk {
                EcPoint::Infinity => assert_eq!(mk.z, 0),
                EcPoint::Affine(wx, _) => {
                    assert_ne!(mk.z, 0);
                    let mx = mod_mul(mk.x, mod_inv_or_gcd(mk.z, p).unwrap(), p);
                    let expected_wx = mod_add(mod_mul(mx, inv_b, p), shift, p);
                    assert_eq!(wx, expected_wx, "mismatch at k={k}");
                }
            }
        }
    }

    #[test]
    fn test_mestre_point_counting_matches_legendre_naive() {
        let mut rng = SplitMix64::new(123456789);
        for &p in &[509u64, 1009, 2003, 4001] {
            for _ in 0..25 {
                let a = rng.gen_range(0, p);
                let b = rng.gen_range(0, p);
                let c = CurveFp { p, a, b };
                if !c.is_nonsingular() {
                    continue;
                }
                let exact = c.count_points_naive();
                let mestre = c.count_points_mestre(&mut rng);
                assert_eq!(exact, mestre, "p={p}, a={a}, b={b}");
            }
        }
    }

    #[test]
    fn test_division_poly_and_velu_tate_invariance() {
        let mut rng = SplitMix64::new(987654321);
        let p = gen_prime_in_range(1 << 15, 1 << 16, &mut rng);
        // Find a prime-order curve over F_p that is Elkies-split at 3, 5, and 7
        let (curve, n) = loop {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let c = CurveFp { p, a, b };
            if !c.is_nonsingular() {
                continue;
            }
            let ord = c.count_points_mestre(&mut rng);
            if is_prime_u64(ord)
                && is_elkies_split(p, ord, 3)
                && is_elkies_split(p, ord, 5)
                && is_elkies_split(p, ord, 7)
            {
                break (c, ord);
            }
        };
        for &ell in &[3u64, 5, 7] {
            let isos = find_velu_isogenies(curve, ell, 6, &mut rng);
            assert!(!isos.is_empty(), "expected Elkies {ell}-isogenies");
            for iso in isos {
                let ord_prime = iso.codomain.count_points_mestre(&mut rng);
                assert_eq!(ord_prime, n, "Tate invariance failed for ell={ell}");
            }
        }
    }

    #[test]
    fn test_ecm_and_brent_rho_factoring() {
        let mut rng = SplitMix64::new(424242);
        let (m, q1, q2) = gen_balanced_semiprime(36, 0.75, 0.95, &mut rng);
        let ecm = ecm_factor_stage12(m, 23, 240, 30, 256, &mut rng).expect("ECM must factor");
        assert!(ecm.factor == q1 || ecm.factor == q2);
        let rho = pollard_rho_brent(m, 32, &mut rng).expect("Brent rho must factor");
        assert!(rho.factor == q1 || rho.factor == q2);
    }

    #[test]
    fn test_pohlig_hellman_and_pollard_rho_w16() {
        let mut rng = SplitMix64::new(777777);
        let p = gen_prime_in_range(1 << 15, 1 << 16, &mut rng);
        // Find a 50-smooth curve and a prime-order curve over the same F_p
        let (c_smooth, ord_s) = loop {
            let c = CurveFp {
                p,
                a: rng.gen_range(1, p),
                b: rng.gen_range(1, p),
            };
            if !c.is_nonsingular() {
                continue;
            }
            let ord = c.count_points_mestre(&mut rng);
            if is_b_smooth(ord, 50) {
                break (c, ord);
            }
        };
        let facs = factor_u64(ord_s);
        let mut g = c_smooth.random_point(&mut rng);
        let mut g_ord = c_smooth.point_order(g, ord_s, &facs);
        for _ in 0..16 {
            let cand = c_smooth.random_point(&mut rng);
            let o = c_smooth.point_order(cand, ord_s, &facs);
            if o > g_ord {
                g = cand;
                g_ord = o;
            }
        }
        let k = rng.gen_range(1, g_ord);
        let q = c_smooth.scalar_mul(k, g);
        let ph = pohlig_hellman_solve(&c_smooth, g, q, g_ord);
        assert!(ph.verified);
        assert_eq!(ph.k_recovered, k);

        // Prime-order curve
        let (c_prime, ord_p) = loop {
            let c = CurveFp {
                p,
                a: rng.gen_range(1, p),
                b: rng.gen_range(1, p),
            };
            if !c.is_nonsingular() {
                continue;
            }
            let ord = c.count_points_mestre(&mut rng);
            if is_prime_u64(ord) {
                break (c, ord);
            }
        };
        let gp = loop {
            let pt = c_prime.random_point(&mut rng);
            if pt != EcPoint::Infinity {
                break pt;
            }
        };
        let kp = rng.gen_range(1, ord_p);
        let qp = c_prime.scalar_mul(kp, gp);
        let rho = pollard_rho_w16_solve(&c_prime, gp, qp, ord_p, &mut rng);
        assert!(rho.verified);
        assert_eq!(rho.k_recovered, kp);
        assert!(rho.peak_bytes < 2048);
    }
}
