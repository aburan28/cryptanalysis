#![forbid(unsafe_code)]

use crate::prng::SplitMix64;

/// Exact modular multiplication counter.
#[derive(Clone, Copy, Debug, Default)]
pub struct FmulCounter {
    pub fmuls: u64,
}

impl FmulCounter {
    #[inline]
    pub fn tick(&mut self, n: u64) {
        self.fmuls = self.fmuls.saturating_add(n);
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(p)) as u64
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
pub fn mod_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn mod_mul_raw(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64, cnt: &mut FmulCounter) -> u64 {
    cnt.tick(1);
    mod_mul_raw(a, b, p)
}

pub fn mod_pow_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul_raw(acc, base, p);
        }
        base = mod_mul_raw(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64, cnt: &mut FmulCounter) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, p, cnt);
        }
        exp >>= 1;
        if exp > 0 {
            base = mod_mul(base, base, p, cnt);
        }
    }
    acc
}

/// Extended Euclidean modular inverse mod prime `p` (charged `ceil(log2 p)` fmuls when counted).
pub fn mod_inv_raw(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(p);
    let mut new_r: i128 = i128::from(a);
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
        t += i128::from(p);
    }
    Some(t as u64)
}

pub fn mod_inv(a: u64, p: u64, cnt: &mut FmulCounter) -> Option<u64> {
    let bits = (64 - p.leading_zeros()).max(1) as u64;
    cnt.tick(bits);
    mod_inv_raw(a, p)
}

/// Fast exact binary Jacobi symbol `(a / n)` for odd `n >= 3`.
#[inline]
pub fn jacobi_symbol(a_in: u64, mut n: u64) -> i64 {
    debug_assert!(n >= 3 && (n & 1) == 1);
    let mut a = a_in % n;
    let mut t: i64 = 1;
    while a != 0 {
        while (a & 1) == 0 {
            a >>= 1;
            let r = n & 7;
            if r == 3 || r == 5 {
                t = -t;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (a & 3) == 3 && (n & 3) == 3 {
            t = -t;
        }
        a %= n;
    }
    if n == 1 {
        t
    } else {
        0
    }
}

/// Deterministic Miller-Rabin primality test exact for all `u64`.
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
        let mut x = mod_pow_raw(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mod_mul_raw(x, x, n);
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

/// Trial division factorization returning `(prime, exponent)` pairs sorted by prime.
pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

/// Find the smallest primitive root `g` of `F_p^*`.
pub fn primitive_root(p: u64) -> (u64, Vec<(u64, u32)>) {
    let factors = factor_u64(p - 1);
    for g in 2..p {
        let mut ok = true;
        for &(q, _) in &factors {
            if mod_pow_raw(g, (p - 1) / q, p) == 1 {
                ok = false;
                break;
            }
        }
        if ok {
            return (g, factors);
        }
    }
    unreachable!("every prime p >= 3 has a primitive root");
}

/// Check if `n` is `b_smooth`-smooth (all prime factors `<= b_smooth`).
#[cfg(test)]
pub fn is_smooth(mut n: u64, b_smooth: u64) -> bool {
    if n == 0 {
        return false;
    }
    let mut d = 2u64;
    while d <= b_smooth && d * d <= n {
        while n.is_multiple_of(d) {
            n /= d;
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    n <= b_smooth
}

pub type SmoothPrimeInfo = (u64, u64, Vec<(u64, u32)>);

/// Generate `count` distinct `bits`-bit primes `p` with `smooth_bound`-smooth `p - 1`.
pub fn gen_smooth_primes(
    bits: u32,
    count: usize,
    smooth_bound: u64,
    rng: &mut SplitMix64,
) -> Vec<SmoothPrimeInfo> {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let mut all_cands: Vec<u64> = Vec::new();
    // Generate all smooth even numbers in [lo - 1, hi - 1] via small prime recursion.
    let small_primes: Vec<u64> = (2..=smooth_bound).filter(|&x| is_prime(x)).collect();
    fn dfs(
        idx: usize,
        cur: u64,
        lo: u64,
        hi: u64,
        primes: &[u64],
        out: &mut Vec<u64>,
    ) {
        if cur >= lo && cur <= hi {
            let p = cur + 1;
            if is_prime(p) {
                out.push(p);
            }
        }
        for i in idx..primes.len() {
            let pr = primes[i];
            if let Some(nxt) = cur.checked_mul(pr) {
                if nxt <= hi {
                    dfs(i, nxt, lo, hi, primes, out);
                }
            }
        }
    }
    // Start with factor 2 since p - 1 is even.
    dfs(0, 2, lo - 1, hi - 1, &small_primes, &mut all_cands);
    all_cands.sort_unstable();
    all_cands.dedup();
    assert!(
        all_cands.len() >= count,
        "need at least {} {}-smooth {}-bit primes, found {}",
        count,
        smooth_bound,
        bits,
        all_cands.len()
    );
    // Deterministic Fisher-Yates prefix selection.
    let mut selected = Vec::with_capacity(count);
    let mut pool = all_cands;
    for i in 0..count {
        let j = i + (rng.gen_range((pool.len() - i) as u64) as usize);
        pool.swap(i, j);
        let p = pool[i];
        let (g, facs) = primitive_root(p);
        selected.push((p, g, facs));
    }
    selected.sort_by_key(|x| x.0);
    selected
}

/// Exact Pohlig-Hellman discrete logarithm `dlog_g(target) in [0, p - 2]` in `F_p^*`.
pub fn pohlig_hellman_fp(
    g: u64,
    target: u64,
    p: u64,
    factors: &[(u64, u32)],
    cnt: &mut FmulCounter,
) -> Option<u64> {
    if target == 0 || target >= p {
        return None;
    }
    let ord = p - 1;
    let mut rem_total: u64 = 0;
    let mut mod_total: u64 = 1;

    for &(q, e) in factors {
        let qe = q.pow(e);
        let g_q = mod_pow(g, ord / q, p, cnt);
        let g_inv = mod_inv(g, p, cnt)?;
        let mut x_q: u64 = 0;
        let mut q_pow: u64 = 1;
        for k in 0..e {
            let shift = mod_pow(g_inv, x_q, p, cnt);
            let shifted = mod_mul(target, shift, p, cnt);
            let exp = ord / (q_pow * q);
            let h_k = mod_pow(shifted, exp, p, cnt);
            // Small subgroup DLP of order q <= smooth_bound via exact scan/BSGS.
            let mut d_k = None;
            let mut cur = 1u64;
            for d in 0..q {
                if cur == h_k {
                    d_k = Some(d);
                    break;
                }
                cur = mod_mul(cur, g_q, p, cnt);
            }
            let d_val = d_k?;
            x_q += d_val * q_pow;
            q_pow *= q;
            let _ = k;
        }
        // CRT combine (rem_total mod mod_total) and (x_q mod qe).
        let inv = mod_inv_raw(mod_total % qe, qe)?;
        let diff = if x_q >= rem_total % qe {
            x_q - (rem_total % qe)
        } else {
            qe - ((rem_total % qe) - x_q)
        };
        let step = ((u128::from(diff) * u128::from(inv)) % u128::from(qe)) as u64;
        rem_total += mod_total * step;
        mod_total *= qe;
    }
    debug_assert_eq!(mod_total, ord);
    debug_assert_eq!(mod_pow_raw(g, rem_total, p), target);
    Some(rem_total)
}

/// Tonelli-Shanks modular square root in `F_p` for odd prime `p`.
pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if jacobi_symbol(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow_raw(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while jacobi_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow_raw(z, q, p);
    let mut t = mod_pow_raw(a, q, p);
    let mut r = mod_pow_raw(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul_raw(t, t, p);
        while tt != 1 {
            tt = mod_mul_raw(tt, tt, p);
            i += 1;
        }
        let b = mod_pow_raw(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul_raw(b, b, p);
        t = mod_mul_raw(t, c, p);
        r = mod_mul_raw(r, b, p);
    }
    Some(r)
}
