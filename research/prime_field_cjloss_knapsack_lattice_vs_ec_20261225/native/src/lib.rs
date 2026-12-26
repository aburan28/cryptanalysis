#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG (splitmix64-v1)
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

    pub fn next_u128(&mut self) -> u128 {
        let hi = self.next_u64() as u128;
        let lo = self.next_u64() as u128;
        (hi << 64) | lo
    }

    pub fn gen_range_u64(&mut self, lo: u64, hi_inclusive: u64) -> u64 {
        debug_assert!(lo <= hi_inclusive);
        let span = hi_inclusive - lo;
        if span == u64::MAX {
            return self.next_u64();
        }
        let width = span + 1;
        let limit = u64::MAX - (u64::MAX % width);
        loop {
            let r = self.next_u64();
            if r < limit {
                return lo + (r % width);
            }
        }
    }

    pub fn gen_range_u128(&mut self, lo: u128, hi_inclusive: u128) -> u128 {
        debug_assert!(lo <= hi_inclusive);
        let span = hi_inclusive - lo;
        if span == u128::MAX {
            return self.next_u128();
        }
        let width = span + 1;
        let limit = u128::MAX - (u128::MAX % width);
        loop {
            let r = self.next_u128();
            if r < limit {
                return lo + (r % width);
            }
        }
    }
}

pub fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

// ============================================================================
// 2. 106-bit Double-Double Arithmetic (DD) for High-Precision LLL GSO
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct DD {
    pub hi: f64,
    pub lo: f64,
}

impl DD {
    pub const ZERO: DD = DD { hi: 0.0, lo: 0.0 };
    pub const ONE: DD = DD { hi: 1.0, lo: 0.0 };

    #[inline]
    pub fn from_f64(x: f64) -> Self {
        Self { hi: x, lo: 0.0 }
    }

    #[inline]
    pub fn from_i128(x: i128) -> Self {
        if x == 0 {
            return Self::ZERO;
        }
        let neg = x < 0;
        let ax = x.unsigned_abs();
        let mask52 = (1u128 << 52) - 1;
        let p0 = (ax & mask52) as f64;
        let p1 = ((ax >> 52) & mask52) as f64;
        let p2 = (ax >> 104) as f64;
        let s52 = f64::from_bits(0x4330_0000_0000_0000); // 2^52
        let s104 = f64::from_bits(0x4670_0000_0000_0000); // 2^104
        let val = Self::from_f64(p2 * s104)
            .dd_add(Self::from_f64(p1 * s52))
            .dd_add(Self::from_f64(p0));
        if neg {
            val.dd_neg()
        } else {
            val
        }
    }

    #[inline]
    pub fn to_f64(self) -> f64 {
        self.hi + self.lo
    }

    #[inline]
    pub fn dd_neg(self) -> Self {
        Self {
            hi: -self.hi,
            lo: -self.lo,
        }
    }

    #[inline]
    fn two_sum(a: f64, b: f64) -> (f64, f64) {
        let s = a + b;
        let v = s - a;
        let e = (a - (s - v)) + (b - v);
        (s, e)
    }

    #[inline]
    fn quick_two_sum(a: f64, b: f64) -> (f64, f64) {
        let s = a + b;
        let e = b - (s - a);
        (s, e)
    }

    #[inline]
    fn two_prod(a: f64, b: f64) -> (f64, f64) {
        let p = a * b;
        let e = a.mul_add(b, -p);
        (p, e)
    }

    #[inline]
    pub fn dd_add(self, other: Self) -> Self {
        let (s1, s2) = Self::two_sum(self.hi, other.hi);
        let (t1, t2) = Self::two_sum(self.lo, other.lo);
        let (s1, s2) = Self::quick_two_sum(s1, s2 + t1);
        let (hi, lo) = Self::quick_two_sum(s1, s2 + t2);
        Self { hi, lo }
    }

    #[inline]
    pub fn dd_sub(self, other: Self) -> Self {
        self.dd_add(other.dd_neg())
    }

    #[inline]
    pub fn dd_mul(self, other: Self) -> Self {
        let (p1, p2) = Self::two_prod(self.hi, other.hi);
        let p2 = p2 + self.hi * other.lo + self.lo * other.hi;
        let (hi, lo) = Self::quick_two_sum(p1, p2);
        Self { hi, lo }
    }

    #[inline]
    pub fn dd_div(self, other: Self) -> Self {
        let q1 = self.hi / other.hi;
        let r = self.dd_sub(other.dd_mul(Self::from_f64(q1)));
        let q2 = r.hi / other.hi;
        let r = r.dd_sub(other.dd_mul(Self::from_f64(q2)));
        let q3 = r.hi / other.hi;
        let (hi, lo) = Self::quick_two_sum(q1, q2);
        Self { hi, lo }.dd_add(Self::from_f64(q3))
    }

    #[inline]
    pub fn round_i128(self) -> i128 {
        let x = self.hi;
        if !x.is_finite() {
            return 0;
        }
        // Round high + low carefully; for |hi| >= 2^53 hi is already an integer.
        if x.abs() >= 4_503_599_627_370_496.0 {
            let hi_i = x.round() as i128;
            let lo_i = self.lo.round() as i128;
            hi_i.saturating_add(lo_i)
        } else {
            (self.hi + self.lo).round() as i128
        }
    }
}

// ============================================================================
// 3. Exact LLL Lattice Reduction (delta = 0.99) & CJLOSS (1991) Solver
// ============================================================================

#[derive(Clone, Debug)]
pub struct LllStats {
    pub ops: u64,
    pub swaps: u64,
    pub overflow_aborts: u64,
}

fn dd_dot(a: &[DD], b: &[DD]) -> DD {
    let mut acc = DD::ZERO;
    for (&x, &y) in a.iter().zip(b.iter()) {
        acc = acc.dd_add(x.dd_mul(y));
    }
    acc
}

/// Compute Modified Gram-Schmidt row `i` from `basis[i]` against `b_star[0..i]` in 106-bit DD.
/// Never squares large entries before orthogonalization, preserving full 106-bit precision.
fn compute_mgs_row(
    basis: &[Vec<i128>],
    i: usize,
    b_star: &mut [Vec<DD>],
    mu: &mut [Vec<DD>],
    b_norm: &mut [DD],
    ops: &mut u64,
) {
    let d = basis[0].len();
    for (dst, &src) in b_star[i].iter_mut().zip(basis[i].iter()) {
        *dst = DD::from_i128(src);
    }
    for j in 0..i {
        let bn = b_norm[j];
        let coeff = if bn.hi > 1e-18 {
            dd_dot(&b_star[i], &b_star[j]).dd_div(bn)
        } else {
            DD::ZERO
        };
        mu[i][j] = coeff;
        if coeff.hi != 0.0 || coeff.lo != 0.0 {
            let (head, tail) = b_star.split_at_mut(i);
            let bj = &head[j];
            let bi = &mut tail[0];
            for (x, &y) in bi.iter_mut().zip(bj.iter()) {
                *x = x.dd_sub(coeff.dd_mul(y));
            }
        }
        *ops += (2 * d) as u64;
    }
    b_norm[i] = dd_dot(&b_star[i], &b_star[i]);
    *ops += d as u64;
}

/// Exact integer-basis LLL reduction with lazy 106-bit Modified Gram-Schmidt
/// and O(d) vector-level swap updates (preserving full MGS precision with zero wasted work).
pub fn lll_reduce(basis: &mut [Vec<i128>], delta: f64) -> LllStats {
    let m = basis.len();
    if m <= 1 {
        return LllStats {
            ops: 0,
            swaps: 0,
            overflow_aborts: 0,
        };
    }
    let d = basis[0].len();
    let mut b_star = vec![vec![DD::ZERO; d]; m];
    let mut mu = vec![vec![DD::ZERO; m]; m];
    let mut b_norm = vec![DD::ZERO; m];
    let mut ops = 0u64;
    let mut swaps = 0u64;
    let mut overflow_aborts = 0u64;

    compute_mgs_row(basis, 0, &mut b_star, &mut mu, &mut b_norm, &mut ops);
    let mut k_max = 0usize;
    let delta_dd = DD::from_f64(delta);
    let mut k = 1usize;
    let max_swaps = 40_000u64;

    while k < m && swaps < max_swaps {
        if k > k_max {
            k_max = k;
            compute_mgs_row(basis, k, &mut b_star, &mut mu, &mut b_norm, &mut ops);
        }

        // Size-reduce row k against j = k-1 down to 0, refreshing MGS row k whenever changed
        // to maintain full 106-bit precision across large-entry low-density lattices.
        for _pass in 0..2 {
            let mut changed = false;
            for j in (0..k).rev() {
                let q = mu[k][j].round_i128();
                if q != 0 {
                    let mut next_row = Vec::with_capacity(d);
                    let mut ok = true;
                    for (&bk, &bj) in basis[k].iter().zip(basis[j].iter()) {
                        if let Some(prod) = q.checked_mul(bj) {
                            if let Some(diff) = bk.checked_sub(prod) {
                                next_row.push(diff);
                            } else {
                                ok = false;
                                break;
                            }
                        } else {
                            ok = false;
                            break;
                        }
                    }
                    if ok {
                        basis[k] = next_row;
                        let q_dd = DD::from_i128(q);
                        mu[k][j] = mu[k][j].dd_sub(q_dd);
                        let (mu_head, mu_tail) = mu.split_at_mut(k);
                        let muj = &mu_head[j];
                        let muk = &mut mu_tail[0];
                        for (mk, &mj) in muk.iter_mut().zip(muj.iter()).take(j) {
                            *mk = mk.dd_sub(q_dd.dd_mul(mj));
                        }
                        ops += (d + j + 1) as u64;
                        changed = true;
                    } else {
                        overflow_aborts += 1;
                    }
                }
            }
            if changed {
                compute_mgs_row(basis, k, &mut b_star, &mut mu, &mut b_norm, &mut ops);
            } else {
                break;
            }
        }

        // Lovasz condition: ||b*_k||^2 >= (delta - mu[k][k-1]^2) ||b*_{k-1}||^2
        let mu_prev = mu[k][k - 1];
        let lhs = b_norm[k];
        let rhs = delta_dd
            .dd_sub(mu_prev.dd_mul(mu_prev))
            .dd_mul(b_norm[k - 1]);
        if lhs.to_f64() < rhs.to_f64() {
            basis.swap(k, k - 1);
            swaps += 1;

            // Exact O(d) MGS vector-level swap update for rows k-1 and k:
            // new_b_star[k-1] = b_star[k] + mu_prev * b_star[k-1]
            let mut new_prev = vec![DD::ZERO; d];
            for c in 0..d {
                new_prev[c] = b_star[k][c].dd_add(mu_prev.dd_mul(b_star[k - 1][c]));
            }
            let b_new = dd_dot(&new_prev, &new_prev);
            if b_new.hi > 1e-18 {
                let mu_new = dd_dot(&b_star[k - 1], &new_prev).dd_div(b_new);
                let mut new_curr = vec![DD::ZERO; d];
                for c in 0..d {
                    new_curr[c] = b_star[k - 1][c].dd_sub(mu_new.dd_mul(new_prev[c]));
                }
                let b_k_new = dd_dot(&new_curr, &new_curr);
                b_star[k - 1] = new_prev;
                b_star[k] = new_curr;
                b_norm[k - 1] = b_new;
                b_norm[k] = b_k_new;
                mu[k][k - 1] = mu_new;
                let (mu_head, mu_tail) = mu.split_at_mut(k);
                let mu_prev_row = &mut mu_head[k - 1];
                let mu_curr_row = &mut mu_tail[0];
                for (a_val, b_val) in mu_prev_row
                    .iter_mut()
                    .zip(mu_curr_row.iter_mut())
                    .take(k - 1)
                {
                    std::mem::swap(a_val, b_val);
                }
                for row in mu.iter_mut().take(k_max + 1).skip(k + 1) {
                    let t = row[k];
                    row[k] = row[k - 1].dd_sub(mu_prev.dd_mul(t));
                    row[k - 1] = t.dd_add(mu_new.dd_mul(row[k]));
                }
                ops += (4 * d + 2 * k_max) as u64;
            } else {
                compute_mgs_row(basis, k - 1, &mut b_star, &mut mu, &mut b_norm, &mut ops);
                compute_mgs_row(basis, k, &mut b_star, &mut mu, &mut b_norm, &mut ops);
            }

            k = if k > 1 { k - 1 } else { 1 };
        } else {
            k += 1;
        }
    }

    LllStats {
        ops,
        swaps,
        overflow_aborts,
    }
}

#[derive(Clone, Debug)]
pub struct CjlossResult {
    pub recovered_eps: Option<Vec<u8>>,
    pub valid_sum: bool,
    pub ops: u64,
    pub swaps: u64,
    pub overflow_aborts: u64,
    pub shortest_norm_sq: f64,
    pub target_norm_sq: f64,
    pub wall_ms: f64,
}

fn penalty_scale(n: usize) -> i128 {
    let s = (n as f64).sqrt().ceil() as i128;
    s + 1
}

fn decode_cjloss_basis(
    basis: &[Vec<i128>],
    n: usize,
    a: &[u128],
    target: u128,
    modulus: Option<u128>,
) -> Option<Vec<u8>> {
    for row in basis {
        if row[n + 1] != 0 {
            continue;
        }
        let marker = row[n];
        if marker != -1 && marker != 1 {
            continue;
        }
        let mut all_pm1 = true;
        for &val in &row[..n] {
            if val != -1 && val != 1 {
                all_pm1 = false;
                break;
            }
        }
        if !all_pm1 {
            continue;
        }
        let mut eps = Vec::with_capacity(n);
        for &val in &row[..n] {
            let bit = (1 - marker * val) / 2;
            eps.push(bit as u8);
        }
        // Verify exact subset sum
        if let Some(m) = modulus {
            let mut acc = 0u128;
            for (&bit, &w) in eps.iter().zip(a.iter()) {
                if bit == 1 {
                    acc = (acc + (w % m)) % m;
                }
            }
            if acc == target % m {
                return Some(eps);
            }
        } else {
            let mut acc = 0u128;
            for (&bit, &w) in eps.iter().zip(a.iter()) {
                if bit == 1 {
                    acc = acc.saturating_add(w);
                }
            }
            if acc == target {
                return Some(eps);
            }
        }
    }
    None
}

fn min_nonzero_norm_sq(basis: &[Vec<i128>]) -> f64 {
    let mut best = f64::INFINITY;
    for row in basis {
        let mut s = 0.0f64;
        for &x in row {
            let xf = x as f64;
            s += xf * xf;
        }
        if s > 0.0 && s < best {
            best = s;
        }
    }
    best
}

/// Exact CJLOSS (1991) centered lattice attack over Z:
/// Finds eps in {0, 1}^n with sum eps_i * a_i == target.
pub fn cjloss_solve_z(a: &[u128], target: u128, delta: f64) -> CjlossResult {
    let t0 = Instant::now();
    let n = a.len();
    let c = penalty_scale(n);
    let mut basis = vec![vec![0i128; n + 2]; n + 1];
    for i in 0..n {
        basis[i][i] = 2;
        basis[i][n + 1] = 2 * c * (a[i] as i128);
    }
    basis[n][..=n].fill(1);
    basis[n][n + 1] = 2 * c * (target as i128);

    let stats = lll_reduce(&mut basis, delta);
    let recovered = decode_cjloss_basis(&basis, n, a, target, None);
    let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
    CjlossResult {
        valid_sum: recovered.is_some(),
        recovered_eps: recovered,
        ops: stats.ops,
        swaps: stats.swaps,
        overflow_aborts: stats.overflow_aborts,
        shortest_norm_sq: min_nonzero_norm_sq(&basis),
        target_norm_sq: (n + 1) as f64,
        wall_ms,
    }
}

/// Exact CJLOSS (1991) centered lattice attack over Z/NZ:
/// Finds eps in {0, 1}^n with sum eps_i * a_i == target (mod modulus).
pub fn cjloss_solve_mod(a: &[u128], target: u128, modulus: u128, delta: f64) -> CjlossResult {
    let t0 = Instant::now();
    let n = a.len();
    let c = penalty_scale(n);
    let mut basis = vec![vec![0i128; n + 2]; n + 2];
    for i in 0..n {
        basis[i][i] = 2;
        basis[i][n + 1] = 2 * c * ((a[i] % modulus) as i128);
    }
    basis[n][..=n].fill(1);
    basis[n][n + 1] = 2 * c * ((target % modulus) as i128);
    basis[n + 1][n + 1] = 2 * c * (modulus as i128);

    let stats = lll_reduce(&mut basis, delta);
    let recovered = decode_cjloss_basis(&basis, n, a, target, Some(modulus));
    let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
    CjlossResult {
        valid_sum: recovered.is_some(),
        recovered_eps: recovered,
        ops: stats.ops,
        swaps: stats.swaps,
        overflow_aborts: stats.overflow_aborts,
        shortest_norm_sq: min_nonzero_norm_sq(&basis),
        target_norm_sq: (n + 1) as f64,
        wall_ms,
    }
}

#[derive(Clone, Debug)]
pub struct IntMitmResult {
    pub recovered_eps: Option<Vec<u8>>,
    pub ops: u64,
    pub wall_ms: f64,
}

/// Exact O(2^{n/2}) Gray-code integer Meet-in-the-Middle subset-sum solver over Z.
pub fn int_mitm_solve_z(a: &[u128], target: u128) -> IntMitmResult {
    let t0 = Instant::now();
    let n = a.len();
    let n1 = n / 2;
    let n2 = n - n1;
    let left_cnt = 1usize << n1;
    let right_cnt = 1usize << n2;

    let mut table: HashMap<u128, u32> = HashMap::with_capacity(left_cnt * 2);
    let mut cur_sum = 0u128;
    let mut ops = 0u64;
    table.insert(0u128, 0u32);
    ops += 1;

    let mut prev_g = 0usize;
    for step in 1..left_cnt {
        let g = step ^ (step >> 1);
        let bit = (prev_g ^ g).trailing_zeros() as usize;
        if (g >> bit) & 1 == 1 {
            cur_sum = cur_sum.wrapping_add(a[bit]);
        } else {
            cur_sum = cur_sum.wrapping_sub(a[bit]);
        }
        table.insert(cur_sum, g as u32);
        ops += 2;
        prev_g = g;
    }

    let mut cur_r = 0u128;
    let mut prev_gr = 0usize;
    for step in 0..right_cnt {
        let g = step ^ (step >> 1);
        if step > 0 {
            let bit = (prev_gr ^ g).trailing_zeros() as usize;
            if (g >> bit) & 1 == 1 {
                cur_r = cur_r.wrapping_add(a[n1 + bit]);
            } else {
                cur_r = cur_r.wrapping_sub(a[n1 + bit]);
            }
            ops += 1;
            prev_gr = g;
        }
        ops += 1;
        if cur_r <= target {
            let need = target - cur_r;
            if let Some(&l_mask) = table.get(&need) {
                let mut eps = vec![0u8; n];
                for (i, slot) in eps.iter_mut().enumerate().take(n1) {
                    *slot = ((l_mask >> i) & 1) as u8;
                }
                for (j, slot) in eps.iter_mut().skip(n1).enumerate().take(n2) {
                    *slot = ((g >> j) & 1) as u8;
                }
                return IntMitmResult {
                    recovered_eps: Some(eps),
                    ops,
                    wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                };
            }
        }
    }

    IntMitmResult {
        recovered_eps: None,
        ops,
        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
    }
}

// ============================================================================
// 4. Prime-Field F_p Arithmetic, Primality & Prime-Order Short-Weierstrass Curves
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldCounter {
    pub fmul: u64,
    pub finv: u64,
    pub ec_ops: u64,
}

impl FieldCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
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
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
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
        t += p as i128;
    }
    Some(t as u64)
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
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a % n == 0 {
            continue;
        }
        let mut x = mod_pow(a % n, d, n);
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

/// Miller-Rabin primality test for u128 moduli (used for high-bit modular knapsacks).
fn mod_mul_u128(mut a: u128, mut b: u128, m: u128) -> u128 {
    a %= m;
    b %= m;
    let mut res = 0u128;
    while b > 0 {
        if b & 1 == 1 {
            res = if res >= m - a { res - (m - a) } else { res + a };
        }
        a = if a >= m - a { a - (m - a) } else { a + a };
        b >>= 1;
    }
    res
}

fn mod_pow_u128(mut base: u128, mut exp: u128, m: u128) -> u128 {
    let mut res = 1u128;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul_u128(res, base, m);
        }
        base = mod_mul_u128(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn is_prime_u128(n: u128) -> bool {
    if n < (u64::MAX as u128) {
        return is_prime_u64(n as u64);
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) || n.is_multiple_of(5) {
        return false;
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u128, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = mod_pow_u128(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul_u128(x, x, n);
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

pub fn sample_prime_u128(bits: u32, rng: &mut SplitMix64) -> u128 {
    let lo = 1u128 << (bits - 1);
    let hi = (1u128 << bits) - 1;
    loop {
        let cand = rng.gen_range_u128(lo, hi) | 1;
        if is_prime_u128(cand) {
            return cand;
        }
    }
}

pub fn sample_prime_u64(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let cand = rng.gen_range_u64(lo, hi) | 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Tonelli-Shanks square root mod odd prime p.
pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if mod_pow(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, q.div_ceil(2), p);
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

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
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
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add_counted(&self, p1: Point, p2: Point, ctr: &mut FieldCounter) -> Point {
        ctr.ec_ops += 1;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling
                    let x1_sq = mod_mul(x1, x1, self.p);
                    let num = mod_add(
                        mod_add(mod_add(x1_sq, x1_sq, self.p), x1_sq, self.p),
                        self.a,
                        self.p,
                    );
                    let den = mod_add(y1, y1, self.p);
                    let inv = mod_inv(den, self.p).expect("non-zero doubling denominator");
                    let lam = mod_mul(num, inv, self.p);
                    let lam2 = mod_mul(lam, lam, self.p);
                    let x3 = mod_sub(mod_sub(lam2, x1, self.p), x1, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    ctr.fmul += 4;
                    ctr.finv += 1;
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv = mod_inv(den, self.p).expect("non-zero addition denominator");
                    let lam = mod_mul(num, inv, self.p);
                    let lam2 = mod_mul(lam, lam, self.p);
                    let x3 = mod_sub(mod_sub(lam2, x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    ctr.fmul += 3;
                    ctr.finv += 1;
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = FieldCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn mul_counted(&self, mut k: u64, mut base: Point, ctr: &mut FieldCounter) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_counted(acc, base, ctr);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_counted(base, base, ctr);
            }
        }
        acc
    }

    pub fn mul(&self, k: u64, base: Point) -> Point {
        let mut dummy = FieldCounter::default();
        self.mul_counted(k, base, &mut dummy)
    }

    /// Sample a random non-infinity point on the curve (with raw parameters p, a, b).
    fn sample_point_raw(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range_u64(0, p - 1);
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
            if let Some(y) = mod_sqrt(rhs, p) {
                if y != 0 {
                    let y_final = if rng.next_u64() & 1 == 0 { y } else { p - y };
                    return Point::Affine(x, y_final);
                }
            }
        }
    }

    /// Find prime group order N in Hasse interval via BSGS if #E(F_p) is prime and N != p.
    fn try_prime_order_bsgs(p: u64, a: u64, b: u64, pt: Point) -> Option<u64> {
        let tmp = Curve {
            bits: 0,
            p,
            a,
            b,
            n: 0,
            g: pt,
        };
        let two_sqrt = ((4.0 * (p as f64)).sqrt().ceil() as u64) + 2;
        let lo = (p + 1).saturating_sub(two_sqrt);
        let hi = p + 1 + two_sqrt;
        let width = hi - lo + 1;
        let m = ((width as f64).sqrt().ceil() as u64) + 1;

        // Baby steps: j*pt for j = 0..m
        let mut baby: HashMap<Point, u64> = HashMap::with_capacity((m as usize) * 2);
        let mut cur = Point::Inf;
        for j in 0..m {
            baby.entry(cur).or_insert(j);
            cur = tmp.add(cur, pt);
        }
        // step = +m * pt; giant = (lo + i*m) * pt; match -giant == j*pt => (lo + i*m + j)*pt == Inf
        let step = cur;
        let mut giant = tmp.mul(lo, pt);
        let mut found: Option<u64> = None;
        for i in 0..=m {
            let neg_g = tmp.neg(giant);
            if let Some(&j) = baby.get(&neg_g) {
                let cand = lo + i * m + j;
                if cand >= lo
                    && cand <= hi
                    && cand > width
                    && cand != p
                    && is_prime_u64(cand)
                    && tmp.mul(cand, pt) == Point::Inf
                {
                    found = Some(cand);
                    break;
                }
            }
            giant = tmp.add(giant, step);
        }
        found
    }

    /// Deterministically generate a non-anomalous, j not in {0, 1728}, prime-order curve of exact bit-length `bits`.
    pub fn generate_prime_order(bits: u32, rng: &mut SplitMix64) -> Self {
        loop {
            let p = sample_prime_u64(bits, rng);
            let a = rng.gen_range_u64(1, p - 1);
            let b = rng.gen_range_u64(1, p - 1);
            // Non-singular discriminant: 4a^3 + 27b^2 != 0 mod p (and a, b != 0 => j not in {0, 1728})
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let g = Self::sample_point_raw(p, a, b, rng);
            if let Some(n) = Self::try_prime_order_bsgs(p, a, b, g) {
                let c = Curve {
                    bits,
                    p,
                    a,
                    b,
                    n,
                    g,
                };
                // Cross-check with 2 independent random points to guarantee exact order = N.
                let p2 = Self::sample_point_raw(p, a, b, rng);
                let p3 = Self::sample_point_raw(p, a, b, rng);
                if c.mul(n, p2) == Point::Inf && c.mul(n, p3) == Point::Inf {
                    return c;
                }
            }
        }
    }
}

// ============================================================================
// 5. EC Solvers: Gray-Code Group-MITM & W=16 <-1>-Negation Pollard Rho
// ============================================================================

#[derive(Clone, Debug)]
pub struct EcSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub ec_ops: u64,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub peak_bytes: u64,
    pub wall_ms: f64,
    pub restarts: u64,
}

/// Exact Gray-code Group Meet-in-the-Middle over a known n-point basis P_i = [a_i]G.
/// Recovers k = sum eps_i a_i mod N when Q = sum eps_i P_i (eps_i in {0, 1}).
pub fn group_mitm_solve(
    curve: &Curve,
    basis_points: &[Point],
    basis_scalars: &[u64],
    target_q: Point,
) -> EcSolveResult {
    let t0 = Instant::now();
    let mut ctr = FieldCounter::default();
    let n = basis_points.len();
    let n1 = n / 2;
    let n2 = n - n1;
    let left_cnt = 1usize << n1;
    let right_cnt = 1usize << n2;

    let neg_points: Vec<Point> = basis_points.iter().map(|&pt| curve.neg(pt)).collect();

    let mut table: HashMap<Point, u32> = HashMap::with_capacity(left_cnt * 2);
    let mut cur = Point::Inf;
    table.insert(cur, 0u32);
    let mut prev_g = 0usize;
    for step in 1..left_cnt {
        let g = step ^ (step >> 1);
        let bit = (prev_g ^ g).trailing_zeros() as usize;
        if (g >> bit) & 1 == 1 {
            cur = curve.add_counted(cur, basis_points[bit], &mut ctr);
        } else {
            cur = curve.add_counted(cur, neg_points[bit], &mut ctr);
        }
        table.entry(cur).or_insert(g as u32);
        prev_g = g;
    }

    // Peak RAM: Point (16B) + u32 (4B) + HashMap control overhead (~12B) = 32 bytes/entry
    let peak_bytes = (table.len() as u64) * 32;

    let mut cur_r = target_q;
    let mut prev_gr = 0usize;
    for step in 0..right_cnt {
        let g = step ^ (step >> 1);
        if step > 0 {
            let bit = (prev_gr ^ g).trailing_zeros() as usize;
            if (g >> bit) & 1 == 1 {
                cur_r = curve.add_counted(cur_r, neg_points[n1 + bit], &mut ctr);
            } else {
                cur_r = curve.add_counted(cur_r, basis_points[n1 + bit], &mut ctr);
            }
            prev_gr = g;
        }
        if let Some(&l_mask) = table.get(&cur_r) {
            let mut k_rec = 0u64;
            for (i, &s) in basis_scalars.iter().enumerate().take(n1) {
                if (l_mask >> i) & 1 == 1 {
                    k_rec = mod_add(k_rec, s % curve.n, curve.n);
                }
            }
            for (j, &s) in basis_scalars.iter().skip(n1).enumerate().take(n2) {
                if (g >> j) & 1 == 1 {
                    k_rec = mod_add(k_rec, s % curve.n, curve.n);
                }
            }
            let verified = curve.mul(k_rec, curve.g) == target_q;
            return EcSolveResult {
                k_rec,
                verified,
                ec_ops: ctr.ec_ops,
                fmul: ctr.fmul,
                finv: ctr.finv,
                ops30: ctr.ops30(),
                peak_bytes,
                wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                restarts: 0,
            };
        }
    }

    EcSolveResult {
        k_rec: 0,
        verified: false,
        ec_ops: ctr.ec_ops,
        fmul: ctr.fmul,
        finv: ctr.finv,
        ops30: ctr.ops30(),
        peak_bytes,
        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
        restarts: 0,
    }
}

/// Canonical <-1> negation representative (x, min(y, p-y)) and updated (u, v) mod N.
#[inline]
fn canonicalize_neg(curve: &Curve, pt: Point, u: u64, v: u64) -> (Point, u64, u64) {
    match pt {
        Point::Inf => (Point::Inf, u, v),
        Point::Affine(x, y) => {
            let neg_y = if y == 0 { 0 } else { curve.p - y };
            if neg_y < y {
                let nu = if u == 0 { 0 } else { curve.n - u };
                let nv = if v == 0 { 0 } else { curve.n - v };
                (Point::Affine(x, neg_y), nu, nv)
            } else {
                (pt, u, v)
            }
        }
    }
}

/// Cold W=16 <-1>-negation-map Pollard rho with Brent cycle detection and 2-cycle escape.
/// Constant O(1) RAM: 16 step entries + 3 walk states (~608 B).
pub fn rho_neg_w16_solve(curve: &Curve, target_q: Point, seed: u64) -> EcSolveResult {
    let t0 = Instant::now();
    let mut ctr = FieldCounter::default();
    let mut rng = SplitMix64::new(seed);
    let mut restarts = 0u64;
    let peak_bytes = 16 * 32 + 3 * 32; // 608 B O(1) RAM

    for attempt in 0..64u64 {
        let salt = mix64(seed ^ attempt.wrapping_mul(0x9e37_79b9_7f4a_7c15));
        // Build W=16 relation-free Teske adding-walk step points S_j = [c_j]G +/- [d_j]Q
        // in O(1) setup (36 EC ops total) using 6 powers of 3: {1, 3, 9, 27, 81, 243}^2.
        let mut g_pow = [Point::Inf; 6];
        let mut g_c = [0u64; 6];
        let mut q_pow = [Point::Inf; 6];
        let mut q_d = [0u64; 6];
        g_pow[0] = curve.g;
        g_c[0] = 1;
        q_pow[0] = target_q;
        q_d[0] = 1;
        for i in 1..6 {
            let g2 = curve.add_counted(g_pow[i - 1], g_pow[i - 1], &mut ctr);
            g_pow[i] = curve.add_counted(g2, g_pow[i - 1], &mut ctr);
            g_c[i] = mod_mul(g_c[i - 1], 3, curve.n);
            let q2 = curve.add_counted(q_pow[i - 1], q_pow[i - 1], &mut ctr);
            q_pow[i] = curve.add_counted(q2, q_pow[i - 1], &mut ctr);
            q_d[i] = mod_mul(q_d[i - 1], 3, curve.n);
        }
        let mut pairs: Vec<(usize, usize)> = Vec::with_capacity(36);
        for gi in 0..6 {
            for qi in 0..6 {
                pairs.push((gi, qi));
            }
        }
        for i in (1..pairs.len()).rev() {
            let j = (rng.next_u64() as usize) % (i + 1);
            pairs.swap(i, j);
        }
        let mut step_c = [0u64; 16];
        let mut step_d = [0u64; 16];
        let mut step_p = [Point::Inf; 16];
        for j in 0..16 {
            let (gi, qi) = pairs[j];
            if rng.next_u64() & 1 == 0 {
                step_c[j] = g_c[gi];
                step_d[j] = q_d[qi];
                step_p[j] = curve.add_counted(g_pow[gi], q_pow[qi], &mut ctr);
            } else {
                step_c[j] = g_c[gi];
                step_d[j] = mod_sub(0, q_d[qi], curve.n);
                step_p[j] = curve.add_counted(g_pow[gi], curve.neg(q_pow[qi]), &mut ctr);
            }
        }

        let step_fn = |pt: Point, u: u64, v: u64, ctr: &mut FieldCounter| -> (Point, u64, u64) {
            let x_val = match pt {
                Point::Inf => 0u64,
                Point::Affine(x, _) => x,
            };
            let idx = (mix64(x_val ^ salt) & 15) as usize;
            let nxt_raw = curve.add_counted(pt, step_p[idx], ctr);
            let nu = mod_add(u, step_c[idx], curve.n);
            let nv = mod_add(v, step_d[idx], curve.n);
            let (nxt, cu, cv) = canonicalize_neg(curve, nxt_raw, nu, nv);
            // Fruitless 2-cycle check under <-1> folding: if nxt leads straight back to pt, double instead.
            let nxt_x = match nxt {
                Point::Inf => 0u64,
                Point::Affine(x, _) => x,
            };
            let idx2 = (mix64(nxt_x ^ salt) & 15) as usize;
            if idx2 == idx {
                let back_raw = curve.add(nxt, step_p[idx]);
                let (back_c, _, _) = canonicalize_neg(curve, back_raw, 0, 0);
                if back_c == pt {
                    let dbl = curve.add_counted(pt, pt, ctr);
                    let du = mod_add(u, u, curve.n);
                    let dv = mod_add(v, v, curve.n);
                    return canonicalize_neg(curve, dbl, du, dv);
                }
            }
            (nxt, cu, cv)
        };

        let s_idx1 = (rng.next_u64() as usize) % 16;
        let s_idx2 = (rng.next_u64() as usize) % 16;
        let u0 = mod_add(step_c[s_idx1], step_c[s_idx2], curve.n);
        let v0 = mod_add(step_d[s_idx1], step_d[s_idx2], curve.n);
        let start_p = curve.add_counted(step_p[s_idx1], step_p[s_idx2], &mut ctr);
        let (mut tort_p, mut tort_u, mut tort_v) = canonicalize_neg(curve, start_p, u0, v0);
        let (mut hare_p, mut hare_u, mut hare_v) = step_fn(tort_p, tort_u, tort_v, &mut ctr);

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = ((curve.n as f64).sqrt() * 25.0) as u64 + 1024;
        let mut steps = 0u64;

        while tort_p != hare_p && steps < max_steps {
            if power == lam {
                tort_p = hare_p;
                tort_u = hare_u;
                tort_v = hare_v;
                power <<= 1;
                lam = 0;
            }
            let (np, nu, nv) = step_fn(hare_p, hare_u, hare_v, &mut ctr);
            hare_p = np;
            hare_u = nu;
            hare_v = nv;
            lam += 1;
            steps += 1;
        }

        if tort_p == hare_p {
            // Try both + and - sign combinations since canonicalize_neg equates P and -P.
            let candidates = [
                (
                    mod_sub(tort_u, hare_u, curve.n),
                    mod_sub(hare_v, tort_v, curve.n),
                ),
                (
                    mod_add(tort_u, hare_u, curve.n),
                    mod_sub(0, mod_add(tort_v, hare_v, curve.n), curve.n),
                ),
            ];
            for (du, dv) in candidates {
                if dv != 0 {
                    if let Some(inv_dv) = mod_inv(dv, curve.n) {
                        let k_cand = mod_mul(du, inv_dv, curve.n);
                        if curve.mul(k_cand, curve.g) == target_q {
                            return EcSolveResult {
                                k_rec: k_cand,
                                verified: true,
                                ec_ops: ctr.ec_ops,
                                fmul: ctr.fmul,
                                finv: ctr.finv,
                                ops30: ctr.ops30(),
                                peak_bytes,
                                wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                                restarts,
                            };
                        }
                    }
                }
            }
        }
        restarts += 1;
    }

    EcSolveResult {
        k_rec: 0,
        verified: false,
        ec_ops: ctr.ec_ops,
        fmul: ctr.fmul,
        finv: ctr.finv,
        ops30: ctr.ops30(),
        peak_bytes,
        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
        restarts,
    }
}

// ============================================================================
// 6. OLS Regression & Uniformity Statistics
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci_low: f64,
    pub ci_high: f64,
    pub n: usize,
}

fn t_crit_975(df: usize) -> f64 {
    match df {
        1 => 12.7062,
        2 => 4.3027,
        3 => 3.1824,
        4 => 2.7764,
        5 => 2.5706,
        6 => 2.4469,
        10 => 2.2281,
        14 => 2.1448,
        18 => 2.1009,
        22 => 2.0739,
        30 => 2.0423,
        _ => {
            if df > 30 {
                1.96 + 2.4 / (df as f64)
            } else {
                2.10
            }
        }
    }
}

pub fn ols_log2_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 3);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (slope * x + intercept);
        sse += r * r;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n - 2;
    let se_slope = ((sse / (df as f64)) / sxx).sqrt();
    let tc = t_crit_975(df);
    OlsFit {
        slope,
        intercept,
        r2,
        ci_low: slope - tc * se_slope,
        ci_high: slope + tc * se_slope,
        n,
    }
}

#[derive(Clone, Debug)]
pub struct UniformityStats {
    pub n: usize,
    pub mean: f64,
    pub variance: f64,
    pub z_mean: f64,
    pub z_var: f64,
    pub chi2: f64,
    pub chi2_df: usize,
    pub max_abs_bin_z: f64,
    pub max_abs_z_all: f64,
    pub exact_zero_count: usize,
    pub bin_counts: Vec<usize>,
}

pub fn uniformity_audit(samples: &[f64], num_bins: usize, exact_zero_count: usize) -> UniformityStats {
    let n = samples.len();
    let nf = n as f64;
    let mean = samples.iter().sum::<f64>() / nf;
    let variance = samples
        .iter()
        .map(|&u| (u - mean) * (u - mean))
        .sum::<f64>()
        / nf;
    let z_mean = (mean - 0.5) / (1.0 / (12.0 * nf)).sqrt();
    let z_var = (variance - 1.0 / 12.0) / (1.0 / (180.0 * nf)).sqrt();

    let mut bins = vec![0usize; num_bins];
    for &u in samples {
        let mut idx = (u * (num_bins as f64)).floor() as usize;
        if idx >= num_bins {
            idx = num_bins - 1;
        }
        bins[idx] += 1;
    }
    let exp = nf / (num_bins as f64);
    let p_bin = 1.0 / (num_bins as f64);
    let sd_bin = (nf * p_bin * (1.0 - p_bin)).sqrt();
    let mut chi2 = 0.0;
    let mut max_abs_bin_z = 0.0f64;
    for &c in &bins {
        let diff = (c as f64) - exp;
        chi2 += (diff * diff) / exp;
        let bz = (diff / sd_bin).abs();
        if bz > max_abs_bin_z {
            max_abs_bin_z = bz;
        }
    }
    let max_abs_z_all = z_mean.abs().max(z_var.abs()).max(max_abs_bin_z);
    UniformityStats {
        n,
        mean,
        variance,
        z_mean,
        z_var,
        chi2,
        chi2_df: num_bins - 1,
        max_abs_bin_z,
        max_abs_z_all,
        exact_zero_count,
        bin_counts: bins,
    }
}

// ============================================================================
// 7. Unit Tests (Fast, Deterministic, Exhaustive Verification)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_dd_precision_i128_roundtrip() {
        let x: i128 = (1i128 << 85) + 123_456_789_012_345_678;
        let y: i128 = (1i128 << 85) + 123_456_789_012_345_600;
        let diff = DD::from_i128(x).dd_sub(DD::from_i128(y));
        assert_eq!(diff.round_i128(), 78);
    }

    #[test]
    fn test_cjloss_z_low_density_and_mitm_parity() {
        let mut rng = SplitMix64::new(42);
        let n = 16usize;
        let max_a = 1u128 << 32; // d = 16 / 32 = 0.50
        let mut a: Vec<u128> = (0..n).map(|_| rng.gen_range_u128(1, max_a)).collect();
        a[0] = rng.gen_range_u128(max_a / 2, max_a);
        let eps: Vec<u8> = (0..n).map(|_| (rng.next_u64() & 1) as u8).collect();
        let target: u128 = a
            .iter()
            .zip(eps.iter())
            .filter(|&(_, &b)| b == 1)
            .map(|(&w, _)| w)
            .sum();

        let cj = cjloss_solve_z(&a, target, 0.99);
        assert!(cj.valid_sum);
        assert_eq!(cj.recovered_eps.as_deref(), Some(eps.as_slice()));

        let mitm = int_mitm_solve_z(&a, target);
        assert_eq!(mitm.recovered_eps.as_deref(), Some(eps.as_slice()));
    }

    #[test]
    fn test_cjloss_mod_low_density_recovery() {
        let mut rng = SplitMix64::new(1337);
        let n = 16usize;
        let modulus = sample_prime_u128(36, &mut rng); // d = 16 / 36 = 0.444
        let a: Vec<u128> = (0..n)
            .map(|_| rng.gen_range_u128(1, modulus - 1))
            .collect();
        let eps: Vec<u8> = (0..n).map(|_| (rng.next_u64() & 1) as u8).collect();
        let mut target = 0u128;
        for (&w, &b) in a.iter().zip(eps.iter()) {
            if b == 1 {
                target = (target + w) % modulus;
            }
        }
        let cj = cjloss_solve_mod(&a, target, modulus, 0.99);
        assert!(cj.valid_sum);
        assert_eq!(cj.recovered_eps.as_deref(), Some(eps.as_slice()));
    }

    #[test]
    fn test_cjloss_high_density_collapse_at_n24() {
        let mut rng = SplitMix64::new(9001);
        let n = 24usize;
        let max_a = 1u128 << 19; // d = 24 / 19 = 1.263
        let mut exact_hits = 0usize;
        for _ in 0..8 {
            let mut a: Vec<u128> = (0..n).map(|_| rng.gen_range_u128(1, max_a)).collect();
            a[0] = rng.gen_range_u128(max_a / 2, max_a);
            let eps: Vec<u8> = (0..n).map(|_| (rng.next_u64() & 1) as u8).collect();
            let target: u128 = a
                .iter()
                .zip(eps.iter())
                .filter(|&(_, &b)| b == 1)
                .map(|(&w, _)| w)
                .sum();
            let cj = cjloss_solve_z(&a, target, 0.99);
            if cj.recovered_eps.as_deref() == Some(eps.as_slice()) {
                exact_hits += 1;
            }
        }
        assert!(exact_hits <= 3, "expected high-density collapse, got {exact_hits}/8");
    }

    #[test]
    fn test_curve_group_mitm_and_rho_neg_w16() {
        let mut rng = SplitMix64::new(7777);
        let curve = Curve::generate_prime_order(16, &mut rng);
        assert!(is_prime_u64(curve.p));
        assert!(is_prime_u64(curve.n));
        assert_ne!(curve.p, curve.n);
        assert!(curve.is_on_curve(curve.g));
        assert_eq!(curve.mul(curve.n, curve.g), Point::Inf);

        // Restricted basis n=8 < b=16
        let basis_scalars: Vec<u64> = (0..8)
            .map(|_| rng.gen_range_u64(1, curve.n - 1))
            .collect();
        let basis_points: Vec<Point> = basis_scalars
            .iter()
            .map(|&a| curve.mul(a, curve.g))
            .collect();
        let eps = [1u8, 0, 1, 1, 0, 1, 0, 1];
        let mut k = 0u64;
        let mut q = Point::Inf;
        for i in 0..8 {
            if eps[i] == 1 {
                k = mod_add(k, basis_scalars[i], curve.n);
                q = curve.add(q, basis_points[i]);
            }
        }
        assert_eq!(curve.mul(k, curve.g), q);

        let mitm = group_mitm_solve(&curve, &basis_points, &basis_scalars, q);
        assert!(mitm.verified);
        assert_eq!(mitm.k_rec, k);

        let rho = rho_neg_w16_solve(&curve, q, 12345);
        assert!(rho.verified);
        assert_eq!(rho.k_rec, k);
        assert!(mitm.ec_ops < rho.ec_ops);
    }

    #[test]
    fn test_x_coord_non_additivity_witness() {
        let mut rng = SplitMix64::new(2026);
        let curve = Curve::generate_prime_order(16, &mut rng);
        let p2 = curve.add(curve.g, curve.g);
        if let (Point::Affine(x1, _), Point::Affine(x2, _)) = (curve.g, p2) {
            let sum_x = mod_add(x1, x1, curve.p);
            assert_ne!(x2, sum_x, "x([2]G) should differ from 2*x(G) mod p");
        } else {
            panic!("unexpected infinity point");
        }
    }
}
