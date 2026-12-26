#![forbid(unsafe_code)]
//! Wave 77A (`PRIME-CLASSGROUP-HAFNER-MCCURLEY-VS-EC-NORM-20261225`):
//! Zero-dependency exact binary quadratic form arithmetic (`Cl(Delta)`),
//! live `L_{|Delta|}[1/2]` Hafner-McCurley index calculus, exact `End(E) = O_K`
//! CM endomorphism commutativity (`Delta_K in {-3, -4, -11, -19}`), prime-field
//! `E(F_p)` multiplicative point-norm decoupling, `S_3` 2-split enrichment,
//! and live head-to-head DLP benchmarks.

use std::collections::{HashMap, HashSet};
use std::time::Instant;

// ============================================================================
// 1. Deterministic PRNG (splitmix64-v1) & Elementary Number Theory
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

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn egcd_i128(a: i128, b: i128) -> (i128, i128, i128) {
    let (mut old_r, mut r) = (a, b);
    let (mut old_s, mut s) = (1i128, 0i128);
    let (mut old_t, mut t) = (0i128, 1i128);
    while r != 0 {
        let q = old_r.div_euclid(r);
        let nr = old_r - q * r;
        let ns = old_s - q * s;
        let nt = old_t - q * t;
        old_r = r;
        r = nr;
        old_s = s;
        s = ns;
        old_t = t;
        t = nt;
    }
    if old_r < 0 {
        (-old_r, -old_s, -old_t)
    } else {
        (old_r, old_s, old_t)
    }
}

pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let (g, x, _) = egcd_i128(i128::from(a % m), i128::from(m));
    if g != 1 {
        None
    } else {
        Some(x.rem_euclid(i128::from(m)) as u64)
    }
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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
    // Deterministic bases for all u64.
    let bases = [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a in &bases {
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

pub fn sieve_primes(limit: usize) -> Vec<u64> {
    if limit < 2 {
        return Vec::new();
    }
    let mut is_comp = vec![false; limit + 1];
    let mut primes = Vec::new();
    for i in 2..=limit {
        if !is_comp[i] {
            primes.push(i as u64);
            let mut j = i.saturating_mul(i);
            while j <= limit {
                is_comp[j] = true;
                j += i;
            }
        }
    }
    primes
}

pub fn kronecker_symbol(delta: i128, p: u64) -> i32 {
    if p == 2 {
        let r = delta.rem_euclid(8);
        match r {
            1 | 7 => 1,
            3 | 5 => -1,
            _ => 0,
        }
    } else {
        let a = delta.rem_euclid(i128::from(p)) as u64;
        if a == 0 {
            return 0;
        }
        let e = mod_pow(a, (p - 1) / 2, p);
        if e == 1 {
            1
        } else {
            -1
        }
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
    if mod_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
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
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n == 0 {
        return 0;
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

// ============================================================================
// 2. Exact Binary Quadratic Forms Cl(Delta) & Hafner-McCurley Index Calculus
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Bqf {
    pub a: i128,
    pub b: i128,
    pub c: i128,
}

impl Bqf {
    pub fn new(a: i128, b: i128, c: i128) -> Self {
        Self { a, b, c }
    }

    pub fn disc(&self) -> i128 {
        self.b * self.b - 4 * self.a * self.c
    }

    pub fn principal(delta: i128) -> Self {
        debug_assert!(delta < 0);
        let b = delta.rem_euclid(2);
        let c = (b * b - delta) / 4;
        let f = Self { a: 1, b, c };
        debug_assert_eq!(f.disc(), delta);
        f.reduce()
    }

    pub fn is_reduced(&self) -> bool {
        self.a > 0
            && self.a <= self.c
            && self.b > -self.a
            && self.b <= self.a
            && (self.a < self.c || self.b >= 0)
    }

    pub fn shift(&self, k: i128) -> Self {
        Self {
            a: self.a,
            b: self.b + 2 * self.a * k,
            c: self.a * k * k + self.b * k + self.c,
        }
    }

    pub fn swap_inv(&self) -> Self {
        Self {
            a: self.c,
            b: -self.b,
            c: self.a,
        }
    }

    pub fn reduce(&self) -> Self {
        let mut a = self.a;
        let mut b = self.b;
        let mut c = self.c;
        let delta = self.disc();
        loop {
            // Normalize -a < b <= a via shift k = floor((a - b) / (2a))
            if b <= -a || b > a {
                let two_a = 2 * a;
                let k = (a - b).div_euclid(two_a);
                b += two_a * k;
                c = (b * b - delta) / (4 * a);
            }
            if a > c {
                std::mem::swap(&mut a, &mut c);
                b = -b;
            } else {
                if a == c && b < 0 {
                    b = -b;
                }
                break;
            }
        }
        let out = Self { a, b, c };
        debug_assert_eq!(out.disc(), delta);
        debug_assert!(out.is_reduced());
        debug_assert!(3 * out.a * out.a <= -delta);
        out
    }

    pub fn neg(&self) -> Self {
        let out = Self {
            a: self.a,
            b: -self.b,
            c: self.c,
        };
        out.reduce()
    }

    pub fn canon_neg(&self) -> (Self, bool) {
        if self.b < 0 {
            (self.neg(), true)
        } else {
            (*self, false)
        }
    }

    /// Exact Dirichlet/Gauss composition of two forms of identical negative discriminant,
    /// followed by Lagrange reduction.
    pub fn compose(f1: Self, f2: Self) -> Self {
        let delta = f1.disc();
        debug_assert_eq!(delta, f2.disc());
        let s = (f1.b + f2.b) / 2;
        let n = (f1.b - f2.b) / 2;
        let (g, x1, y1) = egcd_i128(f1.a, f2.a);
        let (d, x2, y2) = egcd_i128(g, s);
        let _v1 = x1 * x2;
        let v2 = y1 * x2;
        let w = y2;
        let a1d = f1.a / d;
        let a2d = f2.a / d;
        let a3 = a1d * a2d;
        let t = (v2 * n - w * f2.c).rem_euclid(a1d);
        let b3 = f2.b + 2 * a2d * t;
        let c3 = (b3 * b3 - delta) / (4 * a3);
        let out = Self {
            a: a3,
            b: b3,
            c: c3,
        };
        debug_assert_eq!(out.disc(), delta);
        out.reduce()
    }

    pub fn pow(&self, mut exp: u64, delta: i128) -> Self {
        let mut res = Self::principal(delta);
        let mut base = self.reduce();
        while exp > 0 {
            if (exp & 1) == 1 {
                res = Self::compose(res, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = Self::compose(base, base);
            }
        }
        res
    }

    pub fn pow_signed(&self, exp: i64, delta: i128) -> Self {
        if exp == 0 {
            Self::principal(delta)
        } else if exp > 0 {
            self.pow(exp as u64, delta)
        } else {
            self.neg().pow((-exp) as u64, delta)
        }
    }
}

#[derive(Clone, Debug)]
pub struct PrimeFormEntry {
    pub prime: u64,
    pub b_canonical: i128,
    pub form: Bqf,
}

/// Construct canonical split prime form `P_p = reduce(p, b_p, (b_p^2 - delta)/(4p))`
/// with `0 <= b_p < 2p`, `b_p ≡ delta (mod 2)`, `b_p^2 ≡ delta (mod 4p)`.
pub fn make_prime_form(p: u64, delta: i128) -> Option<PrimeFormEntry> {
    if kronecker_symbol(delta, p) != 1 {
        return None;
    }
    let bp: i128 = if p == 2 {
        // delta ≡ 1 (mod 8) -> b = 1 satisfies b^2 = 1 ≡ delta (mod 8)
        1
    } else {
        let r = sqrt_mod_p(delta.rem_euclid(i128::from(p)) as u64, p)?;
        let r_i = i128::from(r);
        let p_i = i128::from(p);
        // Choose r_i or p_i - r_i to match parity of delta and lie in (0, p]
        let cand = if r_i.rem_euclid(2) == delta.rem_euclid(2) {
            r_i
        } else {
            p_i - r_i
        };
        debug_assert!((cand * cand - delta).rem_euclid(4 * p_i) == 0);
        cand
    };
    let p_i = i128::from(p);
    let cp = (bp * bp - delta) / (4 * p_i);
    let raw = Bqf::new(p_i, bp, cp);
    debug_assert_eq!(raw.disc(), delta);
    Some(PrimeFormEntry {
        prime: p,
        b_canonical: bp,
        form: raw.reduce(),
    })
}

pub fn build_factor_base(delta: i128, bound_b: u64) -> Vec<PrimeFormEntry> {
    let primes = sieve_primes(bound_b as usize);
    let mut fb = Vec::new();
    for p in primes {
        if let Some(entry) = make_prime_form(p, delta) {
            fb.push(entry);
        }
    }
    fb
}

/// Factor a reduced form `f = (a, b, c)` over `fb` if `a` is `B`-smooth.
/// Returns sparse `Vec<(fb_idx, signed_exp)>` such that `prod fb[i]^e_i == f`.
pub fn factor_smooth_form(f: Bqf, fb: &[PrimeFormEntry]) -> Option<Vec<(usize, i64)>> {
    let mut rem = f.a as u64;
    let mut exps = Vec::new();
    for (idx, pf) in fb.iter().enumerate() {
        let p = pf.prime;
        if rem.is_multiple_of(p) {
            let mut e = 0i64;
            while rem.is_multiple_of(p) {
                rem /= p;
                e += 1;
            }
            let two_p = 2 * i128::from(p);
            let f_mod = f.b.rem_euclid(two_p);
            let pos_mod = pf.b_canonical.rem_euclid(two_p);
            let neg_mod = (-pf.b_canonical).rem_euclid(two_p);
            let sign = if f_mod == pos_mod {
                1i64
            } else if f_mod == neg_mod {
                -1i64
            } else {
                return None;
            };
            exps.push((idx, sign * e));
            if rem == 1 {
                break;
            }
        }
    }
    if rem == 1 {
        Some(exps)
    } else {
        None
    }
}

pub fn recompose_from_factors(fb: &[PrimeFormEntry], exps: &[(usize, i64)], delta: i128) -> Bqf {
    let mut acc = Bqf::principal(delta);
    for &(idx, e) in exps {
        let term = fb[idx].form.pow_signed(e, delta);
        acc = Bqf::compose(acc, term);
    }
    acc
}

/// Dirichlet Euler product approximation of `h(Delta)` for `Delta < 0`.
pub fn estimate_class_number(delta: i128, small_primes: &[u64]) -> f64 {
    let mut l_val = 1.0f64;
    for &p in small_primes {
        let k = kronecker_symbol(delta, p) as f64;
        l_val /= 1.0 - k / (p as f64);
    }
    ((-delta) as f64).sqrt() * l_val / std::f64::consts::PI
}

/// Exact BSGS order finder for `g` in `Cl(Delta)` anchored near Dirichlet's `h_est`.
pub fn exact_form_order(g: Bqf, delta: i128, h_est: f64) -> Option<u64> {
    let id = Bqf::principal(delta);
    if g == id {
        return Some(1);
    }
    let center = (h_est.round().max(2.0)) as u64;
    let radius = ((0.65 * h_est).ceil().max(128.0)) as u64;
    let lo = center.saturating_sub(radius).max(1);
    let hi = center.saturating_add(radius).max(lo + 16);
    let span = hi - lo + 1;
    let m = (isqrt_u64(span) + 2).max(4);

    // Baby steps: g^j for j in 0..m
    let mut baby: HashMap<Bqf, u64> = HashMap::with_capacity((m as usize) + 4);
    let mut cur = id;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = Bqf::compose(cur, g);
    }
    let step_inv = cur.neg(); // g^{-m}
    let mut giant = g.pow(lo, delta);
    let max_i = (span / m) + 3;
    let mut mult: Option<u64> = None;
    for i in 0..=max_i {
        // Need g^{lo + i*m - j} = id => g^{lo + i*m} = g^j
        if let Some(&j) = baby.get(&giant) {
            let cand = lo + i * m;
            if cand > j {
                let ord_mult = cand - j;
                if g.pow(ord_mult, delta) == id {
                    mult = Some(ord_mult);
                    break;
                }
            }
        }
        // Check g^{lo + i*m + j} = id via inverse lookup
        if let Some(&j) = baby.get(&giant.neg()) {
            let ord_mult = lo + i * m + j;
            if ord_mult > 0 && g.pow(ord_mult, delta) == id {
                mult = Some(ord_mult);
                break;
            }
        }
        giant = Bqf::compose(giant, step_inv.neg()); // multiply by g^m
    }
    let mut ord = mult?;
    for (p, _) in factor_u64(ord) {
        while ord.is_multiple_of(p) && g.pow(ord / p, delta) == id {
            ord /= p;
        }
    }
    Some(ord)
}

#[derive(Clone, Debug)]
pub struct DiscriminantInstance {
    pub bits: u32,
    pub delta: i128,
    pub class_number: u64,
    pub generator: Bqf,
    pub h_estimate: f64,
}

/// Deterministically sample a fundamental discriminant `Delta = -p` (`p ≡ 7 mod 8` prime)
/// of exact bit-length `bits` with certified prime class number `h(Delta) = ord(g) >= 2^{bits/2 - 1}`.
pub fn sample_prime_class_number_discriminant(
    bits: u32,
    rng: &mut SplitMix64,
    small_primes: &[u64],
    used: &HashSet<i128>,
) -> DiscriminantInstance {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    let min_h = 1u64 << ((bits / 2).saturating_sub(1));
    loop {
        let mut p = rng.gen_range(lo, hi);
        p = (p & !7) | 7; // p ≡ 7 (mod 8) => Delta = -p ≡ 1 (mod 8)
        if p < lo {
            p += 8;
        }
        if p >= hi || !is_prime_u64(p) {
            continue;
        }
        let delta = -i128::from(p);
        if used.contains(&delta) {
            continue;
        }
        let h_est = estimate_class_number(delta, small_primes);
        if h_est < (min_h as f64) * 0.9 {
            continue;
        }
        // Generator P_2 (always split since Delta ≡ 1 mod 8)
        let pf2 = match make_prime_form(2, delta) {
            Some(x) => x.form,
            None => continue,
        };
        if pf2 == Bqf::principal(delta) {
            continue;
        }
        let ord = match exact_form_order(pf2, delta, h_est) {
            Some(o) => o,
            None => continue,
        };
        if ord < min_h || !is_prime_u64(ord) {
            continue;
        }
        // Certify h(Delta) == ord (no odd cofactor >= 3):
        // 1) ord within [0.65 * h_est, 1.55 * h_est]
        // 2) First 6 split prime forms all killed by ord
        if (ord as f64) < 0.65 * h_est || (ord as f64) > 1.55 * h_est {
            continue;
        }
        let id = Bqf::principal(delta);
        let mut split_checked = 0usize;
        let mut all_killed = true;
        for &sp in small_primes {
            if let Some(pf) = make_prime_form(sp, delta) {
                if pf.form.pow(ord, delta) != id {
                    all_killed = false;
                    break;
                }
                split_checked += 1;
                if split_checked >= 6 {
                    break;
                }
            }
        }
        if !all_killed {
            continue;
        }
        return DiscriminantInstance {
            bits,
            delta,
            class_number: ord,
            generator: pf2,
            h_estimate: h_est,
        };
    }
}

/// Exhaustive reduced-form count for small discriminants (used in unit tests to verify BSGS).
pub fn exhaustive_class_number(delta: i128) -> u64 {
    let max_a = isqrt_u64(((-delta) / 3) as u64) as i128;
    let mut count = 0u64;
    for a in 1..=max_a {
        for b in (-a + 1)..=a {
            let num = b * b - delta;
            if num % (4 * a) != 0 {
                continue;
            }
            let c = num / (4 * a);
            if a > c || (a == c && b < 0) {
                continue;
            }
            let g1 = gcd_u64(a as u64, b.unsigned_abs() as u64);
            let g2 = gcd_u64(g1, c as u64);
            if g2 == 1 {
                count += 1;
            }
        }
    }
    count
}

// ============================================================================
// 3. Exact Linear Algebra Over F_q (Gaussian Elimination & Matrix Rank)
// ============================================================================

/// Solve `A * x = rhs (mod q)` for prime `q`. Returns `Some(x)` if `A` has full column rank `cols`.
pub fn solve_linear_mod_q(
    rows: &[Vec<u64>],
    rhs: &[u64],
    cols: usize,
    q: u64,
) -> Option<Vec<u64>> {
    let m = rows.len();
    if m < cols {
        return None;
    }
    let mut mat: Vec<Vec<u64>> = rows
        .iter()
        .enumerate()
        .map(|(i, r)| {
            let mut v = Vec::with_capacity(cols + 1);
            for &x in r {
                v.push(x % q);
            }
            v.push(rhs[i] % q);
            v
        })
        .collect();

    let mut piv_row = 0usize;
    for col in 0..cols {
        let mut found = None;
        for (r, row) in mat.iter().enumerate().skip(piv_row) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let r = found?;
        mat.swap(piv_row, r);
        let inv = mod_inv(mat[piv_row][col], q)?;
        for entry in &mut mat[piv_row][col..=cols] {
            *entry = mod_mul(*entry, inv, q);
        }
        let piv_copy = mat[piv_row][col..=cols].to_vec();
        for (r2, row) in mat.iter_mut().enumerate() {
            if r2 == piv_row {
                continue;
            }
            let factor = row[col];
            if factor != 0 {
                for (offset, &pv) in piv_copy.iter().enumerate() {
                    let prod = mod_mul(factor, pv, q);
                    let cur = row[col + offset];
                    row[col + offset] = if cur >= prod { cur - prod } else { q + cur - prod };
                }
            }
        }
        piv_row += 1;
    }

    // Consistency check on remaining rows
    for row in mat.iter().skip(cols) {
        if row[cols] != 0 {
            return None;
        }
    }

    let mut sol = vec![0u64; cols];
    for (c, item) in sol.iter_mut().enumerate() {
        *item = mat[c][cols];
    }
    Some(sol)
}

pub fn matrix_rank_mod_q(rows: &[Vec<u64>], cols: usize, q: u64) -> usize {
    let mut mat: Vec<Vec<u64>> = rows
        .iter()
        .map(|r| r.iter().map(|&x| x % q).collect())
        .collect();
    let mut rank = 0usize;
    for col in 0..cols {
        let mut found = None;
        for (r, row) in mat.iter().enumerate().skip(rank) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(r) = found else { continue };
        mat.swap(rank, r);
        let inv = mod_inv(mat[rank][col], q).unwrap();
        for entry in &mut mat[rank][col..cols] {
            *entry = mod_mul(*entry, inv, q);
        }
        let piv = mat[rank][col..cols].to_vec();
        for row in mat.iter_mut().skip(rank + 1) {
            let factor = row[col];
            if factor != 0 {
                for (off, &pv) in piv.iter().enumerate() {
                    let prod = mod_mul(factor, pv, q);
                    let cur = row[col + off];
                    row[col + off] = if cur >= prod { cur - prod } else { q + cur - prod };
                }
            }
        }
        rank += 1;
        if rank == cols {
            break;
        }
    }
    rank
}

// ============================================================================
// 4. Live Cl(Delta) Solvers: Hafner-McCurley IC & <-1>-Inversion W=16 Rho
// ============================================================================

#[derive(Clone, Debug)]
pub struct ClDlpResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub wall_ms: f64,
    pub fb_size: usize,
    pub relations_collected: usize,
    pub relations_verified: usize,
    pub fb_logs_verified: usize,
}

pub fn choose_hm_bound(delta: i128, scale_c: f64, min_bound: u64) -> u64 {
    let d = (-delta) as f64;
    let ln_d = d.ln();
    let ln_ln_d = ln_d.ln().max(1.0);
    let raw = (scale_c * (0.5 * (ln_d * ln_ln_d).sqrt()).exp()).floor() as u64;
    raw.max(min_bound)
}

/// Live cold end-to-end Hafner-McCurley `Cl(Delta)` Index Calculus solver.
/// Pays all factor-base setup, relation harvesting, linear algebra, and target descent fresh.
pub fn solve_cl_hafner_mccurley(
    inst: &DiscriminantInstance,
    target_h: Bqf,
    scale_c: f64,
    min_bound: u64,
    extra_rels: usize,
    rng: &mut SplitMix64,
) -> ClDlpResult {
    let t0 = Instant::now();
    let q = inst.class_number;
    let delta = inst.delta;
    let g = inst.generator;
    let bound_b = choose_hm_bound(delta, scale_c, min_bound);
    let fb = build_factor_base(delta, bound_b);
    let fb_len = fb.len();
    assert!(fb_len >= 2);

    let mut group_ops = 0u64;
    let mut rows: Vec<Vec<u64>> = Vec::with_capacity(fb_len + extra_rels + 8);
    let mut rhs: Vec<u64> = Vec::with_capacity(fb_len + extra_rels + 8);
    let mut seen_col = vec![false; fb_len];
    let mut rels_verified = 0usize;

    // 1-step random walk: fast power-of-2 step table [g, g^2, g^4, ..., g^64] (6 squarings)
    // plus one deterministic random power for full mixing.
    let mut step_exps: Vec<u64> = Vec::with_capacity(8);
    let mut step_forms: Vec<Bqf> = Vec::with_capacity(8);
    let mut e_pow = 1u64;
    let mut f_pow = g;
    for s_idx in 0..7 {
        step_exps.push(e_pow % q);
        step_forms.push(f_pow);
        if s_idx < 6 {
            e_pow = (e_pow * 2) % q;
            f_pow = Bqf::compose(f_pow, f_pow);
            group_ops += 1;
        }
    }
    let rand_step_e = rng.gen_range(1, q);
    step_exps.push(rand_step_e);
    step_forms.push(g.pow(rand_step_e, delta));
    group_ops += u64::from(64 - rand_step_e.leading_zeros());

    let mut cur_r = rng.gen_range(1, q);
    let mut cur_f = g.pow(cur_r, delta);
    group_ops += u64::from(64 - cur_r.leading_zeros());

    let mut fb_logs: Option<Vec<u64>> = None;
    let mut walk_steps = 0usize;

    while fb_logs.is_none() {
        let idx = (rng.next_u64() as usize) & 7;
        cur_f = Bqf::compose(cur_f, step_forms[idx]);
        group_ops += 1;
        cur_r = (cur_r + step_exps[idx]) % q;
        walk_steps += 1;

        if let Some(exps) = factor_smooth_form(cur_f, &fb) {
            if recompose_from_factors(&fb, &exps, delta) == cur_f {
                rels_verified += 1;
            }
            let mut row = vec![0u64; fb_len];
            for (c_idx, e) in exps {
                seen_col[c_idx] = true;
                let em = i128::from(e).rem_euclid(i128::from(q)) as u64;
                row[c_idx] = (row[c_idx] + em) % q;
            }
            rows.push(row);
            rhs.push(cur_r);
        }

        // If some large FB prime hasn't appeared organically yet after collecting enough relations,
        // probe `cur_f * P_missing` directly (1 composition, exact relation!).
        if rows.len() >= fb_len + extra_rels {
            let mut missing_idx = None;
            for (i, &seen) in seen_col.iter().enumerate() {
                if !seen {
                    missing_idx = Some(i);
                    break;
                }
            }
            if let Some(mi) = missing_idx {
                let probe = Bqf::compose(cur_f, fb[mi].form);
                group_ops += 1;
                if let Some(exps) = factor_smooth_form(probe, &fb) {
                    if recompose_from_factors(&fb, &exps, delta) == probe {
                        rels_verified += 1;
                    }
                    // g^{cur_r} * P_mi = prod P_i^{e_i} => sum e_i x_i - x_mi = cur_r
                    let mut row = vec![0u64; fb_len];
                    for (c_idx, e) in exps {
                        seen_col[c_idx] = true;
                        let em = i128::from(e).rem_euclid(i128::from(q)) as u64;
                        row[c_idx] = (row[c_idx] + em) % q;
                    }
                    seen_col[mi] = true;
                    row[mi] = (row[mi] + q - 1) % q;
                    rows.push(row);
                    rhs.push(cur_r);
                }
            } else if (rows.len() - (fb_len + extra_rels)).is_multiple_of(2) {
                fb_logs = solve_linear_mod_q(&rows, &rhs, fb_len, q);
            }
        }
        assert!(walk_steps < 500_000, "HM relation harvest exceeded budget");
    }

    let logs = fb_logs.unwrap();
    let mut fb_logs_verified = 0usize;
    for (i, &x_i) in logs.iter().enumerate() {
        if g.pow(x_i, delta) == fb[i].form {
            fb_logs_verified += 1;
        }
    }

    // Target relation descent: walk `h * g^r` with 1 composition/step until B-smooth.
    let mut tr = 0u64;
    let mut tf = target_h;
    let k_rec = loop {
        if let Some(exps) = factor_smooth_form(tf, &fb) {
            if recompose_from_factors(&fb, &exps, delta) == tf {
                rels_verified += 1;
            }
            // h * g^tr = prod P_i^{e_i} => k + tr ≡ sum e_i * x_i (mod q)
            let mut sum_log = 0u64;
            for (c_idx, e) in exps {
                let em = i128::from(e).rem_euclid(i128::from(q)) as u64;
                sum_log = (sum_log + mod_mul(em, logs[c_idx], q)) % q;
            }
            let k = if sum_log >= tr {
                sum_log - tr
            } else {
                q + sum_log - tr
            };
            break k;
        }
        let idx = (rng.next_u64() as usize) & 7;
        tf = Bqf::compose(tf, step_forms[idx]);
        group_ops += 1;
        tr = (tr + step_exps[idx]) % q;
    };

    let verified = g.pow(k_rec, delta) == target_h;
    let wall_ms = t0.elapsed().as_secs_f64() * 1e3;

    ClDlpResult {
        k_recovered: k_rec,
        verified,
        group_ops,
        wall_ms,
        fb_size: fb_len,
        relations_collected: rows.len() + 1,
        relations_verified: rels_verified,
        fb_logs_verified,
    }
}

fn hash_bqf(f: Bqf) -> u64 {
    let mut x = (f.a as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ ((f.b as u64).rotate_left(23));
    x ^= x >> 33;
    x = x.wrapping_mul(0xff51_afd7_ed55_8ccd);
    x ^= x >> 33;
    x
}

/// Matched `Cl(Delta)` `<-1>`-inversion `W = 16` Pollard rho (distinguished-point walk with
/// deterministic 4-history fruitless-cycle escape).
pub fn solve_cl_pollard_rho_neg(
    inst: &DiscriminantInstance,
    target_h: Bqf,
    walk_width: usize,
    rng: &mut SplitMix64,
) -> ClDlpResult {
    let t0 = Instant::now();
    let q = inst.class_number;
    let delta = inst.delta;
    let g = inst.generator;
    let mut group_ops = 0u64;

    // Precompute W = 16 step multipliers S_w = g^{a_w} * h^{b_w}
    let mut step_a = Vec::with_capacity(walk_width);
    let mut step_b = Vec::with_capacity(walk_width);
    let mut step_f = Vec::with_capacity(walk_width);
    for _ in 0..walk_width {
        let a = rng.gen_range(1, q);
        let b = rng.gen_range(1, q);
        let fa = g.pow(a, delta);
        let fb = target_h.pow(b, delta);
        let sf = Bqf::compose(fa, fb);
        step_a.push(a);
        step_b.push(b);
        step_f.push(sf);
    }

    // DP mask: theta = 1/4 for small q (< 4096), 1/8 for larger q
    let dp_mask: u64 = if q < 4096 { 3 } else { 7 };
    let max_trail = (dp_mask + 1) * 16;
    let mut dp_table: HashMap<Bqf, (u64, u64)> = HashMap::new();

    let k_rec = loop {
        let mut a = rng.gen_range(1, q);
        let mut b = rng.gen_range(1, q);
        let raw_f = Bqf::compose(g.pow(a, delta), target_h.pow(b, delta));
        let (mut f, flipped) = raw_f.canon_neg();
        if flipped {
            a = (q - a) % q;
            b = (q - b) % q;
        }
        let mut hist = [Bqf::new(0, 0, 0); 4];
        let mut hist_pos = 0usize;
        let mut since_dp = 0u64;

        let mut solved: Option<u64> = None;
        while since_dp < max_trail {
            hist[hist_pos & 3] = f;
            hist_pos += 1;

            let hval = hash_bqf(f);
            let mut idx = (hval as usize) % walk_width;
            let mut tries = 0usize;
            let (nf, na, nb) = loop {
                let cand_raw = Bqf::compose(f, step_f[idx]);
                group_ops += 1;
                let mut ca = (a + step_a[idx]) % q;
                let mut cb = (b + step_b[idx]) % q;
                let (cand, fl) = cand_raw.canon_neg();
                if fl {
                    ca = (q - ca) % q;
                    cb = (q - cb) % q;
                }
                if !hist.contains(&cand) || tries >= 4 {
                    break (cand, ca, cb);
                }
                idx = (idx + 1) % walk_width;
                tries += 1;
            };
            f = nf;
            a = na;
            b = nb;
            since_dp += 1;

            if (hash_bqf(f) & dp_mask) == 0 {
                since_dp = 0;
                if let Some(&(a0, b0)) = dp_table.get(&f) {
                    // Either g^a h^b == g^a0 h^b0 or g^a h^b == (g^a0 h^b0)^{-1}
                    let mut found = None;
                    for &sign in &[1i64, -1i64] {
                        let a_other = if sign == 1 { a0 } else { (q - a0) % q };
                        let b_other = if sign == 1 { b0 } else { (q - b0) % q };
                        let db = (b + q - b_other) % q;
                        if db != 0 {
                            let da = (a_other + q - a) % q;
                            if let Some(inv_db) = mod_inv(db, q) {
                                let cand_k = mod_mul(da, inv_db, q);
                                if g.pow(cand_k, delta) == target_h {
                                    found = Some(cand_k);
                                    break;
                                }
                            }
                        }
                    }
                    if let Some(k) = found {
                        solved = Some(k);
                        break;
                    }
                    // Degenerate collision: start a fresh trail
                    break;
                } else {
                    dp_table.insert(f, (a, b));
                }
            }
        }
        if let Some(k) = solved {
            break k;
        }
    };

    let verified = g.pow(k_rec, delta) == target_h;
    let wall_ms = t0.elapsed().as_secs_f64() * 1e3;

    ClDlpResult {
        k_recovered: k_rec,
        verified,
        group_ops,
        wall_ms,
        fb_size: 0,
        relations_collected: 0,
        relations_verified: 0,
        fb_logs_verified: 0,
    }
}

// ============================================================================
// 5. Prime-Field Elliptic Curves E(F_p), Semaev S_3 & CM Endomorphisms
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub generator: EcPoint,
}

impl Curve {
    pub fn fadd(&self, x: u64, y: u64) -> u64 {
        let s = u128::from(x) + u128::from(y);
        let p = u128::from(self.p);
        (if s >= p { s - p } else { s }) as u64
    }

    pub fn fsub(&self, x: u64, y: u64) -> u64 {
        if x >= y {
            x - y
        } else {
            self.p + x - y
        }
    }

    pub fn fmul(&self, x: u64, y: u64) -> u64 {
        mod_mul(x, y, self.p)
    }

    pub fn finv(&self, x: u64) -> u64 {
        mod_inv(x, self.p).expect("nonzero F_p inverse")
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = self.fmul(x, x);
        let x3 = self.fmul(x2, x);
        let ax = self.fmul(self.a, x);
        self.fadd(self.fadd(x3, ax), self.b)
    }

    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Aff(x, y) => self.fmul(y, y) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Aff(x, y) => {
                if y == 0 {
                    EcPoint::Aff(x, 0)
                } else {
                    EcPoint::Aff(x, self.p - y)
                }
            }
        }
    }

    pub fn canon_neg(&self, pt: EcPoint) -> (EcPoint, bool) {
        match pt {
            EcPoint::Inf => (EcPoint::Inf, false),
            EcPoint::Aff(x, y) => {
                if y > self.p / 2 {
                    (EcPoint::Aff(x, self.p - y), true)
                } else {
                    (pt, false)
                }
            }
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) | (q, EcPoint::Inf) => q,
            (EcPoint::Aff(x1, y1), EcPoint::Aff(x2, y2)) => {
                if x1 == x2 {
                    if self.fadd(y1, y2) == 0 {
                        return EcPoint::Inf;
                    }
                    let x1_2 = self.fmul(x1, x1);
                    let num = self.fadd(self.fmul(3, x1_2), self.a);
                    let den = self.fadd(y1, y1);
                    let lam = self.fmul(num, self.finv(den));
                    let x3 = self.fsub(self.fmul(lam, lam), self.fadd(x1, x2));
                    let y3 = self.fsub(self.fmul(lam, self.fsub(x1, x3)), y1);
                    EcPoint::Aff(x3, y3)
                } else {
                    let num = self.fsub(y2, y1);
                    let den = self.fsub(x2, x1);
                    let lam = self.fmul(num, self.finv(den));
                    let x3 = self.fsub(self.fsub(self.fmul(lam, lam), x1), x2);
                    let y3 = self.fsub(self.fmul(lam, self.fsub(x1, x3)), y1);
                    EcPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: EcPoint) -> EcPoint {
        let mut acc = EcPoint::Inf;
        while k > 0 {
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

    pub fn j_invariant(&self) -> u64 {
        let a3 = self.fmul(self.fmul(self.a, self.a), self.a);
        let b2 = self.fmul(self.b, self.b);
        let num = self.fmul(1728 % self.p, self.fmul(4, a3));
        let den = self.fadd(self.fmul(4, a3), self.fmul(27 % self.p, b2));
        self.fmul(num, self.finv(den))
    }

    pub fn is_nonsingular(&self) -> bool {
        let a3 = self.fmul(self.fmul(self.a, self.a), self.a);
        let b2 = self.fmul(self.b, self.b);
        self.fadd(self.fmul(4, a3), self.fmul(27 % self.p, b2)) != 0
    }

    /// Exact affine Semaev summation polynomial S_3(x1, x2, x3) mod p.
    pub fn eval_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let dx = self.fsub(x1, x2);
        let dx2 = self.fmul(dx, dx);
        let x3_2 = self.fmul(x3, x3);
        let t2 = self.fmul(dx2, x3_2);

        let sx = self.fadd(x1, x2);
        let px = self.fmul(x1, x2);
        let mid = self.fadd(self.fmul(sx, self.fadd(px, self.a)), self.fmul(2, self.b));
        let t1 = self.fmul(self.fmul(2, mid), x3);

        let pa = self.fsub(px, self.a);
        let t0 = self.fsub(self.fmul(pa, pa), self.fmul(self.fmul(4, self.b), sx));

        self.fadd(self.fsub(t2, t1), t0)
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> EcPoint {
        loop {
            let x = rng.gen_range(0, self.p);
            let r = self.rhs(x);
            if let Some(y) = sqrt_mod_p(r, self.p) {
                let y = if (rng.next_u64() & 1) == 0 {
                    y
                } else if y == 0 {
                    0
                } else {
                    self.p - y
                };
                return EcPoint::Aff(x, y);
            }
        }
    }
}

/// Fast Shanks-Mestre prime-order certification for `E(F_p)` (`p >= 37`).
/// Returns `Some((prime_order, generator))` iff `#E(F_p)` is strictly prime.
pub fn certify_prime_order_curve(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<Curve> {
    let raw = Curve {
        p,
        a,
        b,
        order: 0,
        generator: EcPoint::Inf,
    };
    if !raw.is_nonsingular() {
        return None;
    }
    let pt = raw.random_point(rng);
    if pt == EcPoint::Inf {
        return None;
    }
    let two_sqrt_p = 2 * isqrt_u64(p) + 2;
    let lo = (p + 1).saturating_sub(two_sqrt_p);
    let hi = p + 1 + two_sqrt_p;
    let span = hi - lo + 1;
    let m = (isqrt_u64(span) + 2).max(4);

    let mut baby: HashMap<EcPoint, u64> = HashMap::with_capacity((m as usize) + 4);
    let mut cur = EcPoint::Inf;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = raw.add(cur, pt);
    }
    let step = cur; // [m]pt
    let mut giant = raw.scalar_mul(lo, pt);
    let mut ord_mult: Option<u64> = None;
    for i in 0..=((span / m) + 2) {
        if let Some(&j) = baby.get(&giant) {
            let c = lo + i * m;
            if c > j && raw.scalar_mul(c - j, pt) == EcPoint::Inf {
                ord_mult = Some(c - j);
                break;
            }
        }
        if let Some(&j) = baby.get(&raw.neg(giant)) {
            let c = lo + i * m + j;
            if c >= lo && c <= hi && raw.scalar_mul(c, pt) == EcPoint::Inf {
                ord_mult = Some(c);
                break;
            }
        }
        giant = raw.add(giant, step);
    }
    let cand = ord_mult?;
    if cand < lo || cand > hi || !is_prime_u64(cand) {
        return None;
    }
    // For p >= 37, a prime N in Hasse interval killing a non-identity point is unique == #E(F_p).
    let mut g = pt;
    if g == EcPoint::Inf {
        g = raw.random_point(rng);
    }
    Some(Curve {
        p,
        a,
        b,
        order: cand,
        generator: g,
    })
}

pub fn sample_prime_order_ordinary_curve(
    bits: u32,
    rng: &mut SplitMix64,
    used_p: &HashSet<u64>,
) -> Curve {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let p = rng.gen_range(lo, hi) | 1;
        if p < 61 || p >= hi || used_p.contains(&p) || !is_prime_u64(p) {
            continue;
        }
        for _ in 0..24 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            if let Some(c) = certify_prime_order_curve(p, a, b, rng) {
                if c.order != c.p {
                    let j = c.j_invariant();
                    if j != 0 && j != (1728 % p) {
                        return c;
                    }
                }
            }
        }
    }
}

// ============================================================================
// 6. Explicit CM Endomorphisms (Delta_K in {-3, -4, -11, -19}) & Panel 2
// ============================================================================

#[derive(Clone, Debug)]
pub enum CmEndoMap {
    /// j = 0, Delta = -3: (x, y) -> (beta * x, y)
    J0Cubic { beta: u64 },
    /// j = 1728, Delta = -4: (x, y) -> (-x, i_root * y)
    J1728Quartic { i_root: u64 },
    /// Delta = -11 (deg 3) or Delta = -19 (deg 5): Velu isogeny + isomorphism back to E
    VeluCycle {
        kernel_xs: Vec<u64>,
        vs: Vec<u64>,
        us: Vec<u64>,
        iso_s2: u64,
        iso_s3: u64,
        degree: u64,
    },
}

impl CmEndoMap {
    pub fn apply(&self, c: &Curve, pt: EcPoint) -> EcPoint {
        let EcPoint::Aff(x, y) = pt else {
            return EcPoint::Inf;
        };
        match self {
            CmEndoMap::J0Cubic { beta } => EcPoint::Aff(c.fmul(*beta, x), y),
            CmEndoMap::J1728Quartic { i_root } => {
                let nx = if x == 0 { 0 } else { c.p - x };
                EcPoint::Aff(nx, c.fmul(*i_root, y))
            }
            CmEndoMap::VeluCycle {
                kernel_xs,
                vs,
                us,
                iso_s2,
                iso_s3,
                ..
            } => {
                let mut x_acc = x;
                let mut y_factor = 1u64;
                for i in 0..kernel_xs.len() {
                    let xk = kernel_xs[i];
                    if x == xk {
                        return EcPoint::Inf;
                    }
                    let dx = c.fsub(x, xk);
                    let inv_dx = c.finv(dx);
                    let inv_dx2 = c.fmul(inv_dx, inv_dx);
                    let inv_dx3 = c.fmul(inv_dx2, inv_dx);
                    let v = vs[i];
                    let u = us[i];
                    x_acc = c.fadd(x_acc, c.fadd(c.fmul(v, inv_dx), c.fmul(u, inv_dx2)));
                    let term = c.fadd(c.fmul(v, inv_dx2), c.fmul(c.fmul(2, u), inv_dx3));
                    y_factor = c.fsub(y_factor, term);
                }
                let y_prime = c.fmul(y, y_factor);
                EcPoint::Aff(c.fmul(*iso_s2, x_acc), c.fmul(*iso_s3, y_prime))
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct CmCurveInstance {
    pub delta_k: i64,
    pub bits: u32,
    pub curve: Curve,
    pub endo: CmEndoMap,
    pub eigenvalue_lambda: u64,
    pub charpoly_trace: i64,
    pub charpoly_norm: u64,
}

// Minimal univariate polynomial arithmetic over F_p for division polynomial root finding (deg <= 12).
fn poly_trim(mut a: Vec<u64>) -> Vec<u64> {
    while a.last().copied() == Some(0) {
        a.pop();
    }
    a
}

fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            let prod = mod_mul(ai, bj, p);
            let s = u128::from(out[i + j]) + u128::from(prod);
            out[i + j] = (s % u128::from(p)) as u64;
        }
    }
    poly_trim(out)
}

fn poly_rem(mut a: Vec<u64>, b: &[u64], p: u64) -> Vec<u64> {
    a = poly_trim(a);
    let b = poly_trim(b.to_vec());
    if b.is_empty() || a.len() < b.len() {
        return a;
    }
    let inv_lc = mod_inv(*b.last().unwrap(), p).unwrap();
    let db = b.len() - 1;
    while a.len() >= b.len() {
        let shift = a.len() - b.len();
        let coeff = mod_mul(*a.last().unwrap(), inv_lc, p);
        for (i, &bi) in b.iter().enumerate() {
            let sub = mod_mul(coeff, bi, p);
            let cur = a[shift + i];
            a[shift + i] = if cur >= sub { cur - sub } else { p + cur - sub };
        }
        a.truncate(shift + db);
        a = poly_trim(a);
    }
    a
}

fn poly_gcd(mut a: Vec<u64>, mut b: Vec<u64>, p: u64) -> Vec<u64> {
    a = poly_trim(a);
    b = poly_trim(b);
    while !b.is_empty() {
        let r = poly_rem(a, &b, p);
        a = b;
        b = r;
    }
    if let Some(&lc) = a.last() {
        let inv = mod_inv(lc, p).unwrap();
        for c in &mut a {
            *c = mod_mul(*c, inv, p);
        }
    }
    a
}

fn poly_pow_mod(mut base: Vec<u64>, mut exp: u64, modulus: &[u64], p: u64) -> Vec<u64> {
    let mut res = vec![1u64];
    base = poly_rem(base, modulus, p);
    while exp > 0 {
        if (exp & 1) == 1 {
            res = poly_rem(poly_mul(&res, &base, p), modulus, p);
        }
        exp >>= 1;
        if exp > 0 {
            base = poly_rem(poly_mul(&base, &base, p), modulus, p);
        }
    }
    res
}

fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let ai = a.get(i).copied().unwrap_or(0);
        let bi = b.get(i).copied().unwrap_or(0);
        *slot = if ai >= bi { ai - bi } else { p + ai - bi };
    }
    poly_trim(out)
}

fn poly_roots_fp(f: &[u64], p: u64, rng: &mut SplitMix64) -> Vec<u64> {
    let f = poly_trim(f.to_vec());
    if f.len() <= 1 {
        return Vec::new();
    }
    // g = gcd(f(x), x^p - x)
    let xp = poly_pow_mod(vec![0, 1], p, &f, p);
    let xpx = poly_sub(&xp, &[0, 1], p);
    let g = poly_gcd(f, xpx, p);
    let mut roots = Vec::new();
    let mut stack = vec![g];
    while let Some(cur) = stack.pop() {
        if cur.len() <= 1 {
            continue;
        }
        if cur.len() == 2 {
            // x + c0 = 0 => x = -c0
            let r = if cur[0] == 0 { 0 } else { p - cur[0] };
            roots.push(r);
            continue;
        }
        let a = rng.gen_range(0, p);
        let h = poly_pow_mod(vec![a, 1], (p - 1) / 2, &cur, p);
        let h1 = poly_sub(&h, &[1], p);
        let d = poly_gcd(cur.clone(), h1, p);
        if d.len() > 1 && d.len() < cur.len() {
            // Exact quotient cur / d
            let mut q_poly = Vec::new();
            let mut rem = cur;
            let inv_lc = mod_inv(*d.last().unwrap(), p).unwrap();
            let dd = d.len() - 1;
            let deg_q = rem.len() - d.len();
            q_poly.resize(deg_q + 1, 0);
            while rem.len() >= d.len() {
                let sh = rem.len() - d.len();
                let co = mod_mul(*rem.last().unwrap(), inv_lc, p);
                q_poly[sh] = co;
                for (i, &di) in d.iter().enumerate() {
                    let sub = mod_mul(co, di, p);
                    let cv = rem[sh + i];
                    rem[sh + i] = if cv >= sub { cv - sub } else { p + cv - sub };
                }
                rem.truncate(sh + dd);
                rem = poly_trim(rem);
            }
            stack.push(d);
            stack.push(poly_trim(q_poly));
        } else {
            stack.push(cur);
        }
    }
    roots.sort_unstable();
    roots.dedup();
    roots
}

fn psi3_poly(c: &Curve) -> Vec<u64> {
    // 3 x^4 + 6 A x^2 + 12 B x - A^2
    let a2 = c.fmul(c.a, c.a);
    let c0 = if a2 == 0 { 0 } else { c.p - a2 };
    let c1 = c.fmul(12 % c.p, c.b);
    let c2 = c.fmul(6 % c.p, c.a);
    let c4 = 3 % c.p;
    poly_trim(vec![c0, c1, c2, 0, c4])
}

fn psi5_poly(c: &Curve) -> Vec<u64> {
    // psi_5(x) = 5 x^12 + 62 A x^10 + 380 B x^9 - 105 A^2 x^8 + 240 A B x^7
    //          + (-300 A^3 - 240 B^2) x^6 - 696 A^2 B x^5 + (-125 A^4 - 1920 A B^2) x^4
    //          + (-80 A^3 B - 1600 B^3) x^3 + (-50 A^5 - 240 A^2 B^2) x^2
    //          + (-100 A^4 B - 640 A B^3) x + (A^6 - 32 A^3 B^2 - 256 B^4)
    let p = c.p;
    let to_fp = |v: i128| -> u64 { v.rem_euclid(i128::from(p)) as u64 };
    let a = c.a;
    let b = c.b;
    let a2 = c.fmul(a, a);
    let a3 = c.fmul(a2, a);
    let a4 = c.fmul(a2, a2);
    let a5 = c.fmul(a4, a);
    let a6 = c.fmul(a3, a3);
    let b2 = c.fmul(b, b);
    let b3 = c.fmul(b2, b);
    let b4 = c.fmul(b2, b2);

    let term = |k: i128, m: u64| -> u64 { mod_mul(to_fp(k), m, p) };
    let add = |x: u64, y: u64| -> u64 { c.fadd(x, y) };

    let c12 = to_fp(5);
    let c11 = 0u64;
    let c10 = term(62, a);
    let c9 = term(380, b);
    let c8 = term(-105, a2);
    let c7 = term(240, c.fmul(a, b));
    let c6 = add(term(-300, a3), term(-240, b2));
    let c5 = term(-696, c.fmul(a2, b));
    let c4 = add(term(-125, a4), term(-1920, c.fmul(a, b2)));
    let c3 = add(term(-80, c.fmul(a3, b)), term(-1600, b3));
    let c2 = add(term(-50, a5), term(-240, c.fmul(a2, b2)));
    let c1 = add(term(-100, c.fmul(a4, b)), term(-640, c.fmul(a, b3)));
    let c0 = add(add(a6, term(-32, c.fmul(a3, b2))), term(-256, b4));

    poly_trim(vec![c0, c1, c2, c3, c4, c5, c6, c7, c8, c9, c10, c11, c12])
}

/// Try building an exact Velu endomorphism `E -> E` from kernel abscissas `kernel_xs`
/// of degree `2 * kernel_xs.len() + 1` (for `Delta = -11` deg 3 or `Delta = -19` deg 5).
fn try_build_velu_endo(c: &Curve, kernel_xs: &[u64]) -> Option<(CmEndoMap, u64, i64, u64)> {
    let mut vs = Vec::with_capacity(kernel_xs.len());
    let mut us = Vec::with_capacity(kernel_xs.len());
    let mut v_sum = 0u64;
    let mut w_sum = 0u64;
    for &xk in kernel_xs {
        let gx = c.fadd(c.fmul(3, c.fmul(xk, xk)), c.a);
        let v = c.fmul(2, gx);
        let u = c.fmul(4, c.rhs(xk));
        let w = c.fadd(u, c.fmul(xk, v));
        vs.push(v);
        us.push(u);
        v_sum = c.fadd(v_sum, v);
        w_sum = c.fadd(w_sum, w);
    }
    let a_prime = c.fsub(c.a, c.fmul(5, v_sum));
    let b_prime = c.fsub(c.b, c.fmul(7, w_sum));
    if a_prime == 0 || b_prime == 0 || c.a == 0 || c.b == 0 {
        return None;
    }
    // Check j(E') == j(E) and compute isomorphism (s^2 x', s^3 y') from E' -> E:
    // s^4 * a_prime = a, s^6 * b_prime = b => s^2 = (b * a_prime) / (b_prime * a)
    let s2 = c.fmul(
        c.fmul(c.b, a_prime),
        c.finv(c.fmul(b_prime, c.a)),
    );
    let s4 = c.fmul(s2, s2);
    let s6 = c.fmul(s4, s2);
    if c.fmul(s4, a_prime) != c.a || c.fmul(s6, b_prime) != c.b {
        return None;
    }
    let s = sqrt_mod_p(s2, c.p)?;
    let s3 = c.fmul(s2, s);
    let degree = (2 * kernel_xs.len() + 1) as u64;
    let map = CmEndoMap::VeluCycle {
        kernel_xs: kernel_xs.to_vec(),
        vs,
        us,
        iso_s2: s2,
        iso_s3: s3,
        degree,
    };

    // Verify homomorphism on generator and find exact characteristic eigenvalue mod N:
    // alpha^2 - tr * alpha + deg = 0 with tr in {-1, +1}
    let g = c.generator;
    let ag = map.apply(c, g);
    if !c.is_on_curve(ag) || ag == EcPoint::Inf {
        return None;
    }
    let a2g = map.apply(c, ag);
    let deg_g = c.scalar_mul(degree, g);
    let lhs = c.add(a2g, deg_g);
    let tr = if lhs == ag {
        1i64
    } else if lhs == c.neg(ag) {
        -1i64
    } else {
        return None;
    };

    // Solve lambda^2 - tr * lambda + degree ≡ 0 (mod N)
    let n = c.order;
    // disc = 1 - 4 * degree (mod N)
    let disc_n = (1i128 - 4 * i128::from(degree)).rem_euclid(i128::from(n)) as u64;
    let sq = sqrt_mod_p(disc_n, n)?;
    let inv2 = mod_inv(2, n)?;
    let tr_n = i128::from(tr).rem_euclid(i128::from(n)) as u64;
    let l1 = mod_mul((tr_n + sq) % n, inv2, n);
    let l2 = mod_mul((tr_n + n - sq) % n, inv2, n);
    let lam = if c.scalar_mul(l1, g) == ag {
        l1
    } else if c.scalar_mul(l2, g) == ag {
        l2
    } else {
        return None;
    };
    Some((map, lam, tr, degree))
}

pub fn sample_cm_curve_with_endo(
    delta_k: i64,
    bits: u32,
    rng: &mut SplitMix64,
) -> CmCurveInstance {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let p = rng.gen_range(lo, hi) | 1;
        if p < 61 || p >= hi || !is_prime_u64(p) {
            continue;
        }
        match delta_k {
            -3 => {
                if p % 3 != 1 {
                    continue;
                }
                // Find nontrivial cube root beta of 1 mod p
                let mut beta = 0u64;
                for base in 2..p {
                    let cand = mod_pow(base, (p - 1) / 3, p);
                    if cand != 1 {
                        beta = cand;
                        break;
                    }
                }
                for _ in 0..12 {
                    let b = rng.gen_range(1, p);
                    if let Some(c) = certify_prime_order_curve(p, 0, b, rng) {
                        if c.order == c.p || c.order % 3 != 1 {
                            continue;
                        }
                        let endo = CmEndoMap::J0Cubic { beta };
                        let ag = endo.apply(&c, c.generator);
                        // Solve lambda^2 + lambda + 1 ≡ 0 (mod N)
                        let n = c.order;
                        let disc = (n - 3) % n;
                        if let Some(sq) = sqrt_mod_p(disc, n) {
                            let inv2 = mod_inv(2, n).unwrap();
                            let l1 = mod_mul((n - 1 + sq) % n, inv2, n);
                            let l2 = mod_mul((2 * n - 1 - sq) % n, inv2, n);
                            let lam = if c.scalar_mul(l1, c.generator) == ag {
                                l1
                            } else if c.scalar_mul(l2, c.generator) == ag {
                                l2
                            } else {
                                continue;
                            };
                            return CmCurveInstance {
                                delta_k,
                                bits,
                                curve: c,
                                endo,
                                eigenvalue_lambda: lam,
                                charpoly_trace: -1,
                                charpoly_norm: 1,
                            };
                        }
                    }
                }
            }
            -4 => {
                if p % 4 != 1 {
                    continue;
                }
                let Some(i_root) = sqrt_mod_p(p - 1, p) else {
                    continue;
                };
                // Every j=1728 curve y^2 = x^3 + A x has rational 2-torsion (0,0),
                // so minimal order is #E(F_p) = 2 * q with q prime (prime-order subgroup <G>).
                let two_sqrt_p = 2 * isqrt_u64(p) + 2;
                let h_lo = (p + 1).saturating_sub(two_sqrt_p);
                let h_hi = p + 1 + two_sqrt_p;
                for _ in 0..16 {
                    let a = rng.gen_range(1, p);
                    // Non-square A gives cofactor 2 (when 2 || #E)
                    if mod_pow(a, (p - 1) / 2, p) == 1 {
                        continue;
                    }
                    let raw = Curve {
                        p,
                        a,
                        b: 0,
                        order: 0,
                        generator: EcPoint::Inf,
                    };
                    if !raw.is_nonsingular() {
                        continue;
                    }
                    let pt = raw.random_point(rng);
                    let g = raw.add(pt, pt);
                    if g == EcPoint::Inf {
                        continue;
                    }
                    // Find prime q with 2*q in [h_lo, h_hi] and [q]g == Inf via BSGS
                    let q_lo = h_lo.div_ceil(2);
                    let q_hi = h_hi / 2;
                    let span = q_hi.saturating_sub(q_lo) + 1;
                    let m = (isqrt_u64(span) + 2).max(4);
                    let mut baby: HashMap<EcPoint, u64> = HashMap::with_capacity((m as usize) + 4);
                    let mut cur = EcPoint::Inf;
                    for j in 0..m {
                        baby.entry(cur).or_insert(j);
                        cur = raw.add(cur, g);
                    }
                    let step = cur;
                    let mut giant = raw.scalar_mul(q_lo, g);
                    let mut found_q: Option<u64> = None;
                    for ii in 0..=((span / m) + 2) {
                        if let Some(&j) = baby.get(&giant) {
                            let cand = q_lo + ii * m;
                            if cand > j && raw.scalar_mul(cand - j, g) == EcPoint::Inf {
                                found_q = Some(cand - j);
                                break;
                            }
                        }
                        if let Some(&j) = baby.get(&raw.neg(giant)) {
                            let cand = q_lo + ii * m + j;
                            if cand >= q_lo && cand <= q_hi && raw.scalar_mul(cand, g) == EcPoint::Inf {
                                found_q = Some(cand);
                                break;
                            }
                        }
                        giant = raw.add(giant, step);
                    }
                    let Some(q) = found_q else { continue };
                    if q < q_lo || q > q_hi || !is_prime_u64(q) || q % 4 != 1 {
                        continue;
                    }
                    let c = Curve {
                        p,
                        a,
                        b: 0,
                        order: q,
                        generator: g,
                    };
                    let endo = CmEndoMap::J1728Quartic { i_root };
                    let ag = endo.apply(&c, g);
                    if let Some(l1) = sqrt_mod_p(q - 1, q) {
                        let l2 = q - l1;
                        let lam = if c.scalar_mul(l1, g) == ag {
                            l1
                        } else if c.scalar_mul(l2, g) == ag {
                            l2
                        } else {
                            continue;
                        };
                        return CmCurveInstance {
                            delta_k,
                            bits,
                            curve: c,
                            endo,
                            eigenvalue_lambda: lam,
                            charpoly_trace: 0,
                            charpoly_norm: 1,
                        };
                    }
                }
            }
            -11 => {
                if kronecker_symbol(-11, p) != 1 {
                    continue;
                }
                // j = -32768 -> canonical short Weierstrass E0: y^2 = x^3 - 264 x + 1694
                let a0 = (-264i128).rem_euclid(i128::from(p)) as u64;
                let b0 = 1694 % p;
                let mut d_list = vec![1u64];
                // Also try a quadratic non-residue twist
                for cand in 2..p {
                    if mod_pow(cand, (p - 1) / 2, p) == p - 1 {
                        d_list.push(cand);
                        break;
                    }
                }
                for d in d_list {
                    let d2 = mod_mul(d, d, p);
                    let d3 = mod_mul(d2, d, p);
                    let a = mod_mul(a0, d2, p);
                    let b = mod_mul(b0, d3, p);
                    if let Some(c) = certify_prime_order_curve(p, a, b, rng) {
                        if c.order == c.p {
                            continue;
                        }
                        let roots = poly_roots_fp(&psi3_poly(&c), p, rng);
                        for x0 in roots {
                            if let Some((endo, lam, tr, deg)) = try_build_velu_endo(&c, &[x0]) {
                                return CmCurveInstance {
                                    delta_k,
                                    bits,
                                    curve: c,
                                    endo,
                                    eigenvalue_lambda: lam,
                                    charpoly_trace: tr,
                                    charpoly_norm: deg,
                                };
                            }
                        }
                    }
                }
            }
            -19 => {
                if kronecker_symbol(-19, p) != 1 {
                    continue;
                }
                // j = -884736 -> canonical short Weierstrass E0: y^2 = x^3 - 152 x + 722
                let a0 = (-152i128).rem_euclid(i128::from(p)) as u64;
                let b0 = 722 % p;
                let mut d_list = vec![1u64];
                for cand in 2..p {
                    if mod_pow(cand, (p - 1) / 2, p) == p - 1 {
                        d_list.push(cand);
                        break;
                    }
                }
                for d in d_list {
                    let d2 = mod_mul(d, d, p);
                    let d3 = mod_mul(d2, d, p);
                    let a = mod_mul(a0, d2, p);
                    let b = mod_mul(b0, d3, p);
                    if let Some(c) = certify_prime_order_curve(p, a, b, rng) {
                        if c.order == c.p {
                            continue;
                        }
                        let roots = poly_roots_fp(&psi5_poly(&c), p, rng);
                        for &x1 in &roots {
                            // x([2]P) from x1 without needing sqrt(rhs(x1))
                            let r1 = c.rhs(x1);
                            if r1 == 0 {
                                continue;
                            }
                            let x1_2 = c.fmul(x1, x1);
                            let x1_4 = c.fmul(x1_2, x1_2);
                            let a2 = c.fmul(c.a, c.a);
                            let num = c.fadd(
                                c.fsub(
                                    c.fsub(x1_4, c.fmul(2, c.fmul(c.a, x1_2))),
                                    c.fmul(8, c.fmul(c.b, x1)),
                                ),
                                a2,
                            );
                            let den = c.fmul(4, r1);
                            let x2 = c.fmul(num, c.finv(den));
                            if x2 == x1 || !roots.contains(&x2) {
                                continue;
                            }
                            if let Some((endo, lam, tr, deg)) = try_build_velu_endo(&c, &[x1, x2]) {
                                return CmCurveInstance {
                                    delta_k,
                                    bits,
                                    curve: c,
                                    endo,
                                    eigenvalue_lambda: lam,
                                    charpoly_trace: tr,
                                    charpoly_norm: deg,
                                };
                            }
                        }
                    }
                }
            }
            _ => unreachable!("unsupported CM discriminant"),
        }
    }
}

// ============================================================================
// 7. Prime-Field E(F_p) Solvers: <-1>-Inversion W=16 Rho & Optimal m=2 S_3 IC
// ============================================================================

#[derive(Clone, Debug)]
pub struct EcDlpResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub wall_ms: f64,
    pub fb_size: usize,
    pub relations_collected: usize,
    pub s3_verified_relations: usize,
}

fn hash_ec(pt: EcPoint) -> u64 {
    match pt {
        EcPoint::Inf => 0x1234_5678_9abc_def0,
        EcPoint::Aff(x, y) => {
            let mut h = x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ y.rotate_left(29);
            h ^= h >> 33;
            h = h.wrapping_mul(0xff51_afd7_ed55_8ccd);
            h ^= h >> 33;
            h
        }
    }
}

/// Prime-field `E(F_p)` `<-1>`-inversion `W = 16` Pollard rho (exact counterpart to `Cl(Delta)`).
pub fn solve_ec_pollard_rho_neg(
    c: &Curve,
    target_q: EcPoint,
    walk_width: usize,
    rng: &mut SplitMix64,
) -> EcDlpResult {
    let t0 = Instant::now();
    let n = c.order;
    let g = c.generator;
    let mut group_ops = 0u64;

    let mut step_a = Vec::with_capacity(walk_width);
    let mut step_b = Vec::with_capacity(walk_width);
    let mut step_p = Vec::with_capacity(walk_width);
    for _ in 0..walk_width {
        let a = rng.gen_range(1, n);
        let b = rng.gen_range(1, n);
        let sp = c.add(c.scalar_mul(a, g), c.scalar_mul(b, target_q));
        step_a.push(a);
        step_b.push(b);
        step_p.push(sp);
    }

    let dp_mask: u64 = if n < 4096 { 3 } else { 7 };
    let max_trail = (dp_mask + 1) * 16;
    let mut dp_table: HashMap<EcPoint, (u64, u64)> = HashMap::new();

    let k_rec = loop {
        let mut a = rng.gen_range(1, n);
        let mut b = rng.gen_range(1, n);
        let raw_p = c.add(c.scalar_mul(a, g), c.scalar_mul(b, target_q));
        let (mut pt, fl) = c.canon_neg(raw_p);
        if fl {
            a = (n - a) % n;
            b = (n - b) % n;
        }
        let mut hist = [EcPoint::Inf; 4];
        let mut hist_pos = 0usize;
        let mut since_dp = 0u64;
        let mut solved = None;

        while since_dp < max_trail {
            hist[hist_pos & 3] = pt;
            hist_pos += 1;

            let mut idx = (hash_ec(pt) as usize) % walk_width;
            let mut tries = 0usize;
            let (np, na, nb) = loop {
                let cand_raw = c.add(pt, step_p[idx]);
                group_ops += 1;
                let mut ca = (a + step_a[idx]) % n;
                let mut cb = (b + step_b[idx]) % n;
                let (cand, f2) = c.canon_neg(cand_raw);
                if f2 {
                    ca = (n - ca) % n;
                    cb = (n - cb) % n;
                }
                if !hist.contains(&cand) || tries >= 4 {
                    break (cand, ca, cb);
                }
                idx = (idx + 1) % walk_width;
                tries += 1;
            };
            pt = np;
            a = na;
            b = nb;
            since_dp += 1;

            if (hash_ec(pt) & dp_mask) == 0 {
                since_dp = 0;
                if let Some(&(a0, b0)) = dp_table.get(&pt) {
                    let mut found = None;
                    for &sign in &[1i64, -1i64] {
                        let a_other = if sign == 1 { a0 } else { (n - a0) % n };
                        let b_other = if sign == 1 { b0 } else { (n - b0) % n };
                        let db = (b + n - b_other) % n;
                        if db != 0 {
                            let da = (a_other + n - a) % n;
                            if let Some(inv_db) = mod_inv(db, n) {
                                let cand_k = mod_mul(da, inv_db, n);
                                if c.scalar_mul(cand_k, g) == target_q {
                                    found = Some(cand_k);
                                    break;
                                }
                            }
                        }
                    }
                    if let Some(k) = found {
                        solved = Some(k);
                        break;
                    }
                    break;
                } else {
                    dp_table.insert(pt, (a, b));
                }
            }
        }
        if let Some(k) = solved {
            break k;
        }
    };

    let verified = c.scalar_mul(k_rec, g) == target_q;
    let wall_ms = t0.elapsed().as_secs_f64() * 1e3;

    EcDlpResult {
        k_recovered: k_rec,
        verified,
        group_ops,
        wall_ms,
        fb_size: 0,
        relations_collected: 0,
        s3_verified_relations: 0,
    }
}

/// Optimal `O(N^{2/3})` prime-field `E(F_p)` `m = 2` Semaev `S_3` Index Calculus solver.
/// Factor base size `F = max(8, ceil(N^{1/3}))` with `P_0 = G`, pair-indexed `+-P_i +- P_j`,
/// `100%` algebraic `S_3(x_i, x_j, x_R) == 0` certification, and exact Gaussian elimination mod `N`.
pub fn solve_ec_s3_m2_ic(
    c: &Curve,
    target_q: EcPoint,
    extra_rels: usize,
    rng: &mut SplitMix64,
) -> EcDlpResult {
    let t0 = Instant::now();
    let n = c.order;
    let g = c.generator;
    let f_size = ((n as f64).cbrt().ceil() as usize).max(8);
    let mut group_ops = 0u64;

    // Build factor base of F distinct-x points starting with P_0 = G
    let mut fb: Vec<EcPoint> = Vec::with_capacity(f_size);
    let mut seen_x: HashSet<u64> = HashSet::with_capacity(f_size * 2);
    if let EcPoint::Aff(gx, _) = g {
        fb.push(g);
        seen_x.insert(gx);
    }
    while fb.len() < f_size {
        let pt = c.random_point(rng);
        if let EcPoint::Aff(x, _) = pt {
            if seen_x.insert(x) {
                fb.push(pt);
            }
        }
    }

    // Precompute pair table for all 0 <= i < j < F: P_i + P_j and P_i - P_j
    // (Also i == j for 2*P_i)
    let mut pair_table: HashMap<u64, (usize, usize, i8, u64)> =
        HashMap::with_capacity(f_size * f_size);
    for (i, &pi) in fb.iter().enumerate() {
        let dbl = c.add(pi, pi);
        group_ops += 1;
        if let EcPoint::Aff(rx, ry) = dbl {
            pair_table.entry(rx).or_insert((i, i, 1, ry));
        }
        for (j, &pj) in fb.iter().enumerate().skip(i + 1) {
            let sum = c.add(pi, pj);
            group_ops += 1;
            if let EcPoint::Aff(rx, ry) = sum {
                pair_table.entry(rx).or_insert((i, j, 1, ry));
            }
            let diff = c.add(pi, c.neg(pj));
            group_ops += 1;
            if let EcPoint::Aff(rx, ry) = diff {
                pair_table.entry(rx).or_insert((i, j, -1, ry));
            }
        }
    }

    // 1-step walk R = [r]G + [s]Q to harvest F + extra_rels independent relations
    // Unknowns: x_1, ..., x_{F-1}, k (total F unknowns since x_0 = log_G(P_0) = 1).
    let num_vars = f_size;
    let step_r: Vec<u64> = (0..8).map(|_| rng.gen_range(1, n)).collect();
    let step_s: Vec<u64> = (0..8).map(|_| rng.gen_range(1, n)).collect();
    let mut step_pts = Vec::with_capacity(8);
    for w in 0..8 {
        let pt = c.add(c.scalar_mul(step_r[w], g), c.scalar_mul(step_s[w], target_q));
        step_pts.push(pt);
    }

    let mut cur_r = rng.gen_range(1, n);
    let mut cur_s = rng.gen_range(1, n);
    let mut cur_p = c.add(c.scalar_mul(cur_r, g), c.scalar_mul(cur_s, target_q));

    let mut rows: Vec<Vec<u64>> = Vec::with_capacity(num_vars + extra_rels + 8);
    let mut rhs: Vec<u64> = Vec::with_capacity(num_vars + extra_rels + 8);
    let mut s3_verified = 0usize;
    let mut seen_var = vec![false; num_vars];
    let mut solution: Option<Vec<u64>> = None;

    while solution.is_none() {
        let w = (rng.next_u64() as usize) & 7;
        cur_p = c.add(cur_p, step_pts[w]);
        group_ops += 1;
        cur_r = (cur_r + step_r[w]) % n;
        cur_s = (cur_s + step_s[w]) % n;

        if let EcPoint::Aff(rx, ry) = cur_p {
            if let Some(&(i, j, sign_j, expected_y)) = pair_table.get(&rx) {
                let s_tot: i64 = if ry == expected_y {
                    1
                } else if c.fadd(ry, expected_y) == 0 {
                    -1
                } else {
                    continue;
                };
                // Algebraic S_3(x(P_i), x(P_j), x(R)) == 0 verification
                if let (EcPoint::Aff(xi, _), EcPoint::Aff(xj, _)) = (fb[i], fb[j]) {
                    if c.eval_s3(xi, xj, rx) == 0 {
                        s3_verified += 1;
                    }
                }
                // Relation: cur_r + cur_s * k ≡ s_tot * (x_i + sign_j * x_j) (mod N)
                // Rewrite: s_tot * x_i + s_tot * sign_j * x_j - cur_s * k ≡ cur_r (mod N)
                // Move x_0 (= 1) contribution to RHS!
                let mut row = vec![0u64; num_vars];
                let mut b_val = cur_r;
                let add_coeff = |idx: usize, coeff: i64, row: &mut [u64], b_val: &mut u64| {
                    let cm = i128::from(coeff).rem_euclid(i128::from(n)) as u64;
                    if idx == 0 {
                        // Move cm * 1 to RHS -> subtract cm from b_val
                        *b_val = (*b_val + n - cm) % n;
                    } else {
                        row[idx - 1] = (row[idx - 1] + cm) % n;
                    }
                };
                add_coeff(i, s_tot, &mut row, &mut b_val);
                add_coeff(j, s_tot * i64::from(sign_j), &mut row, &mut b_val);
                let neg_s = (n - cur_s) % n;
                row[num_vars - 1] = (row[num_vars - 1] + neg_s) % n;
                for (c_idx, &v) in row.iter().enumerate() {
                    if v != 0 {
                        seen_var[c_idx] = true;
                    }
                }
                rows.push(row);
                rhs.push(b_val);

                if rows.len() >= num_vars + extra_rels
                    && seen_var.iter().all(|&x| x)
                    && (rows.len() - (num_vars + extra_rels)).is_multiple_of(2)
                {
                    solution = solve_linear_mod_q(&rows, &rhs, num_vars, n);
                }
            }
        }
    }

    let sol = solution.unwrap();
    let k_rec = sol[num_vars - 1];
    let verified = c.scalar_mul(k_rec, g) == target_q;
    let wall_ms = t0.elapsed().as_secs_f64() * 1e3;

    EcDlpResult {
        k_recovered: k_rec,
        verified,
        group_ops,
        wall_ms,
        fb_size: f_size,
        relations_collected: rows.len(),
        s3_verified_relations: s3_verified,
    }
}

// ============================================================================
// 8. Smoothness & Statistical Utilities (OLS, Z-Scores)
// ============================================================================

pub fn factor_smooth_u64(mut x: u64, primes: &[u64]) -> Option<Vec<(usize, u32)>> {
    if x == 0 {
        return None;
    }
    let mut out = Vec::new();
    for (idx, &p) in primes.iter().enumerate() {
        if x.is_multiple_of(p) {
            let mut e = 0u32;
            while x.is_multiple_of(p) {
                x /= p;
                e += 1;
            }
            out.push((idx, e));
            if x == 1 {
                break;
            }
        }
    }
    if x == 1 {
        Some(out)
    } else {
        None
    }
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r_squared: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n >= 3 && n == ys.len());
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
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let err = ys[i] - (intercept + slope * xs[i]);
        sse += err * err;
    }
    let r_squared = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = (n - 2) as f64;
    let se_slope = (sse / (df * sxx)).sqrt();
    // Exact t_{0.975, df} approximation (accurate to < 0.002 for df >= 10)
    let t_crit = match n - 2 {
        14 => 2.1448,
        30 => 2.0423,
        _ => 1.96 + 2.37 / df + 2.8 / (df * df),
    };
    OlsFit {
        slope,
        intercept,
        r_squared,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
        n,
    }
}

pub fn two_proportion_z(k1: u64, n1: u64, k2: u64, n2: u64) -> f64 {
    if n1 == 0 || n2 == 0 {
        return 0.0;
    }
    let p1 = (k1 as f64) / (n1 as f64);
    let p2 = (k2 as f64) / (n2 as f64);
    let p_pool = ((k1 + k2) as f64) / ((n1 + n2) as f64);
    let se = (p_pool * (1.0 - p_pool) * (1.0 / (n1 as f64) + 1.0 / (n2 as f64))).sqrt();
    if se == 0.0 {
        0.0
    } else {
        (p1 - p2) / se
    }
}

// ============================================================================
// 9. Comprehensive Release Unit Tests (< 2 s)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bqf_sl2z_reduction_composition_and_exhaustive_class_number() {
        let small_primes = sieve_primes(500);
        let mut rng = SplitMix64::new(123456789);
        let used = HashSet::new();
        let inst = sample_prime_class_number_discriminant(18, &mut rng, &small_primes, &used);
        assert_eq!(inst.class_number, exhaustive_class_number(inst.delta));

        let g = inst.generator;
        let id = Bqf::principal(inst.delta);
        assert_eq!(g.pow(inst.class_number, inst.delta), id);

        for _ in 0..100 {
            let e1 = rng.gen_range(1, inst.class_number);
            let e2 = rng.gen_range(1, inst.class_number);
            let e3 = rng.gen_range(1, inst.class_number);
            let f1 = g.pow(e1, inst.delta);
            let f2 = g.pow(e2, inst.delta);
            let f3 = g.pow(e3, inst.delta);
            assert!(f1.is_reduced());
            assert_eq!(f1.disc(), inst.delta);
            assert!(3 * f1.a * f1.a <= -inst.delta);
            assert_eq!(Bqf::compose(f1, f2), Bqf::compose(f2, f1));
            assert_eq!(
                Bqf::compose(Bqf::compose(f1, f2), f3),
                Bqf::compose(f1, Bqf::compose(f2, f3))
            );
            assert_eq!(Bqf::compose(f1, f1.neg()), id);
            assert_eq!(f1.shift(3).disc(), inst.delta);
            assert_eq!(f1.swap_inv().disc(), inst.delta);
        }
    }

    #[test]
    fn test_prime_form_factorization_and_live_hm_vs_rho() {
        let small_primes = sieve_primes(1000);
        let mut rng = SplitMix64::new(987654321);
        let used = HashSet::new();
        let inst = sample_prime_class_number_discriminant(28, &mut rng, &small_primes, &used);
        let fb = build_factor_base(inst.delta, 67);
        let mut smooth_ok = 0usize;
        let mut cur = inst.generator;
        for _ in 0..500 {
            cur = Bqf::compose(cur, inst.generator);
            if let Some(exps) = factor_smooth_form(cur, &fb) {
                assert_eq!(recompose_from_factors(&fb, &exps, inst.delta), cur);
                smooth_ok += 1;
            }
        }
        assert!(smooth_ok >= 50);

        let k_true = rng.gen_range(2, inst.class_number - 1);
        let h = inst.generator.pow(k_true, inst.delta);
        let hm = solve_cl_hafner_mccurley(&inst, h, 1.15, 17, 6, &mut rng);
        assert!(hm.verified);
        assert_eq!(hm.k_recovered, k_true);
        assert_eq!(hm.relations_collected, hm.relations_verified);
        assert_eq!(hm.fb_logs_verified, hm.fb_size);

        let rho = solve_cl_pollard_rho_neg(&inst, h, 16, &mut rng);
        assert!(rho.verified);
        assert_eq!(rho.k_recovered, k_true);
    }

    #[test]
    fn test_cm_endomorphisms_all_four_families() {
        let mut rng = SplitMix64::new(20261225);
        for &dk in &[-3i64, -4, -11, -19] {
            let cm = sample_cm_curve_with_endo(dk, 14, &mut rng);
            let c = &cm.curve;
            let p_pt = c.generator;
            let ap = cm.endo.apply(c, p_pt);
            assert!(c.is_on_curve(ap));
            assert_eq!(ap, c.scalar_mul(cm.eigenvalue_lambda, p_pt));

            let k = rng.gen_range(2, c.order - 1);
            let q_pt = c.scalar_mul(k, p_pt);
            let aq = cm.endo.apply(c, q_pt);
            assert_eq!(aq, c.scalar_mul(k, ap));
            assert_eq!(aq, c.scalar_mul(cm.eigenvalue_lambda, q_pt));

            // Verify homomorphism alpha(P + Q) == alpha(P) + alpha(Q)
            let pq = c.add(p_pt, q_pt);
            assert_eq!(cm.endo.apply(c, pq), c.add(ap, aq));
        }
    }

    #[test]
    fn test_ec_rho_and_s3_m2_ic_verified() {
        let mut rng = SplitMix64::new(55555555);
        let used = HashSet::new();
        let c = sample_prime_order_ordinary_curve(14, &mut rng, &used);
        let k_true = rng.gen_range(2, c.order - 1);
        let q = c.scalar_mul(k_true, c.generator);

        let rho = solve_ec_pollard_rho_neg(&c, q, 16, &mut rng);
        assert!(rho.verified);
        assert_eq!(rho.k_recovered, k_true);

        let ic = solve_ec_s3_m2_ic(&c, q, 4, &mut rng);
        assert!(ic.verified);
        assert_eq!(ic.k_recovered, k_true);
        assert_eq!(ic.relations_collected, ic.s3_verified_relations);
    }
}
