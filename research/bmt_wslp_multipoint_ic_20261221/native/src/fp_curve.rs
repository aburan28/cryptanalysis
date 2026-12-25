//! Counted `F_p` arithmetic (`p < 2^62`), Montgomery simultaneous batch inversion,
//! algebraic Cantor-Zassenhaus root extraction, univariate polynomial helpers,
//! and strictly ordinary non-special prime-field elliptic-curve safety guardrails
//! (`j != 0, 1728`, Tate/modpoly non-isogenous, non-supersingular, non-anomalous,
//! MOV `k >= 25`, sub-`sqrt(n)` factor-base gate, and `O(log n)` Hasse-interval
//! prime-order verification for 60-bit curves without `0..p` scans).

use std::cell::Cell;

thread_local! {
    static COUNTING_ACTIVE: Cell<bool> = const { Cell::new(false) };
    static ADDS: Cell<u64> = const { Cell::new(0) };
    static MULS: Cell<u64> = const { Cell::new(0) };
    static INVS: Cell<u64> = const { Cell::new(0) };
}

/// Exact counted `F_p` field operation ledger.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FieldOpCounts {
    pub adds: u64,
    pub muls: u64,
    pub invs: u64,
}

impl FieldOpCounts {
    /// Unit-inversion convention (`adds + muls + invs`), matching `f4_fp::FieldOpCounts::total()`.
    #[inline]
    pub fn unit_inv_total(self) -> u64 {
        self.adds + self.muls + self.invs
    }

    /// Full Fermat-exponentiation convention (`adds + muls + invs * fermat_inv_muls(p)`).
    #[inline]
    pub fn fermat_total(self, p: u64) -> u64 {
        self.adds + self.muls + self.invs * fermat_inv_muls(p)
    }

    /// 256-bit cryptographic prime Fermat equivalent (`380` multiplications per inversion).
    #[inline]
    pub fn fermat_256_equiv(self) -> u64 {
        self.adds + self.muls + 380 * self.invs
    }

    #[inline]
    pub fn plus(self, other: Self) -> Self {
        Self {
            adds: self.adds + other.adds,
            muls: self.muls + other.muls,
            invs: self.invs + other.invs,
        }
    }
}

/// Exact multiplication count of binary square-and-multiply `a^(p - 2) mod p`.
pub fn fermat_inv_muls(p: u64) -> u64 {
    if p <= 3 {
        return 1;
    }
    let exp = p - 2;
    let bits = 64 - exp.leading_zeros() as u64;
    let ones = exp.count_ones() as u64;
    (bits - 1) + (ones - 1)
}

/// RAII panic-safe and nesting-safe counted execution scope: preserves and accumulates
/// any enclosing counter state even if `f` unwinds.
pub fn with_op_counting<R>(f: impl FnOnce() -> R) -> (R, FieldOpCounts) {
    struct OpGuard {
        was_active: bool,
        prev_adds: u64,
        prev_muls: u64,
        prev_invs: u64,
    }
    impl Drop for OpGuard {
        fn drop(&mut self) {
            let cur_adds = ADDS.with(|c| c.get());
            let cur_muls = MULS.with(|c| c.get());
            let cur_invs = INVS.with(|c| c.get());
            COUNTING_ACTIVE.with(|a| a.set(self.was_active));
            if self.was_active {
                ADDS.with(|c| c.set(self.prev_adds + cur_adds));
                MULS.with(|c| c.set(self.prev_muls + cur_muls));
                INVS.with(|c| c.set(self.prev_invs + cur_invs));
            } else {
                ADDS.with(|c| c.set(self.prev_adds));
                MULS.with(|c| c.set(self.prev_muls));
                INVS.with(|c| c.set(self.prev_invs));
            }
        }
    }

    let guard = OpGuard {
        was_active: COUNTING_ACTIVE.with(|a| a.get()),
        prev_adds: ADDS.with(|c| c.get()),
        prev_muls: MULS.with(|c| c.get()),
        prev_invs: INVS.with(|c| c.get()),
    };
    COUNTING_ACTIVE.with(|a| a.set(true));
    ADDS.with(|c| c.set(0));
    MULS.with(|c| c.set(0));
    INVS.with(|c| c.set(0));

    let out = f();
    let counts = FieldOpCounts {
        adds: ADDS.with(|c| c.get()),
        muls: MULS.with(|c| c.get()),
        invs: INVS.with(|c| c.get()),
    };
    drop(guard);
    (out, counts)
}

#[inline]
pub fn addmod(a: u64, b: u64, p: u64) -> u64 {
    COUNTING_ACTIVE.with(|act| {
        if act.get() {
            ADDS.with(|c| c.set(c.get() + 1));
        }
    });
    let s = (a as u128) + (b as u128);
    let pu = p as u128;
    (if s >= pu { s - pu } else { s }) as u64
}

#[inline]
pub fn submod(a: u64, b: u64, p: u64) -> u64 {
    COUNTING_ACTIVE.with(|act| {
        if act.get() {
            ADDS.with(|c| c.set(c.get() + 1));
        }
    });
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn negmod(a: u64, p: u64) -> u64 {
    let r = a % p;
    if r == 0 {
        0
    } else {
        COUNTING_ACTIVE.with(|act| {
            if act.get() {
                ADDS.with(|c| c.set(c.get() + 1));
            }
        });
        p - r
    }
}

#[inline]
pub fn mulmod(a: u64, b: u64, p: u64) -> u64 {
    COUNTING_ACTIVE.with(|act| {
        if act.get() {
            MULS.with(|c| c.set(c.get() + 1));
        }
    });
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

fn powmod_uncounted(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m <= 1 {
        return 0;
    }
    base %= m;
    let mut acc = 1u64;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = (((acc as u128) * (base as u128)) % (m as u128)) as u64;
        }
        exp >>= 1;
        if exp > 0 {
            base = (((base as u128) * (base as u128)) % (m as u128)) as u64;
        }
    }
    acc
}

pub fn powmod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    base %= p;
    let mut acc = 1u64;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mulmod(acc, base, p);
        }
        exp >>= 1;
        if exp > 0 {
            base = mulmod(base, base, p);
        }
    }
    acc
}

/// Extended Euclidean modular inverse counted as 1 `invs` unit (`fermat_inv_muls(p)` Fermat muls).
#[inline]
pub fn invmod(a: u64, p: u64) -> u64 {
    let r = a % p;
    assert!(r != 0, "invmod(0) mod {p}");
    COUNTING_ACTIVE.with(|act| {
        if act.get() {
            INVS.with(|c| c.set(c.get() + 1));
        }
    });
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut rem: i128 = p as i128;
    let mut new_rem: i128 = r as i128;
    while new_rem != 0 {
        let q = rem / new_rem;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = rem - q * new_rem;
        rem = new_rem;
        new_rem = tmp_r;
    }
    assert_eq!(rem, 1, "gcd({r}, {p}) != 1");
    if t < 0 {
        t += p as i128;
    }
    t as u64
}

/// Montgomery's simultaneous batch inversion (`3*(k - 1)` multiplications + `1` single inversion
/// across all `k` nonzero elements; `0` entries map to `0`).
pub fn montgomery_batch_invert_in_place(vals: &mut [u64], indices: &[usize], p: u64) {
    if indices.is_empty() {
        return;
    }
    if indices.len() == 1 {
        let i0 = indices[0];
        vals[i0] = invmod(vals[i0], p);
        return;
    }
    let m = indices.len();
    let mut pref = Vec::with_capacity(m);
    let mut acc = 1u64;
    for &idx in indices {
        pref.push(acc);
        acc = mulmod(acc, vals[idx], p);
    }
    let mut inv_acc = invmod(acc, p);
    for k in (0..m).rev() {
        let idx = indices[k];
        let orig = vals[idx];
        vals[idx] = mulmod(inv_acc, pref[k], p);
        if k > 0 {
            inv_acc = mulmod(inv_acc, orig, p);
        }
    }
}

/// Deterministic Miller-Rabin primality test for all `u64`.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for sm in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == sm {
            return true;
        }
        if n.is_multiple_of(sm) {
            return false;
        }
    }
    let mut d = n - 1;
    let s = d.trailing_zeros();
    d >>= s;
    for a_raw in [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        let a = a_raw % n;
        if a == 0 {
            continue;
        }
        let mut x = powmod_uncounted(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = (((x as u128) * (x as u128)) % (n as u128)) as u64;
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

pub fn is_perfect_square_u128(n: u128) -> bool {
    if n <= 1 {
        return true;
    }
    let mut x = (n as f64).sqrt() as u128;
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    x * x == n
}

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    if powmod_uncounted(r, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}

/// Deterministic Tonelli-Shanks canonical square root in `[0, (p - 1) / 2]`.
pub fn sqrt_mod_p_det(a: u64, p: u64) -> Option<u64> {
    let r0 = a % p;
    if r0 == 0 {
        return Some(0);
    }
    if legendre_symbol(r0, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = powmod_uncounted(r0, (p + 1) / 4, p);
        return Some(r.min(p - r));
    }
    let mut q = p - 1;
    let s = q.trailing_zeros();
    q >>= s;
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = powmod_uncounted(z, q, p);
    let mut t = powmod_uncounted(r0, q, p);
    let mut r = powmod_uncounted(r0, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = (((t as u128) * (t as u128)) % (p as u128)) as u64;
        while tmp != 1 {
            tmp = (((tmp as u128) * (tmp as u128)) % (p as u128)) as u64;
            i += 1;
        }
        let b = powmod_uncounted(c, 1u64 << (m - i - 1), p);
        m = i;
        c = (((b as u128) * (b as u128)) % (p as u128)) as u64;
        t = (((t as u128) * (c as u128)) % (p as u128)) as u64;
        r = (((r as u128) * (b as u128)) % (p as u128)) as u64;
    }
    Some(r.min(p - r))
}

// ── Univariate Polynomial Arithmetic & Algebraic Cantor-Zassenhaus (`0` `0..p` scans!) ──

pub type UniPoly = Vec<u64>;

pub fn uni_trim(mut f: UniPoly) -> UniPoly {
    while f.last() == Some(&0) {
        f.pop();
    }
    f
}

pub fn uni_add(a: &[u64], b: &[u64], p: u64) -> UniPoly {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = if av == 0 {
            bv
        } else if bv == 0 {
            av
        } else {
            addmod(av, bv, p)
        };
    }
    uni_trim(out)
}

pub fn uni_sub(a: &[u64], b: &[u64], p: u64) -> UniPoly {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = if bv == 0 {
            av
        } else if av == 0 {
            negmod(bv, p)
        } else {
            submod(av, bv, p)
        };
    }
    uni_trim(out)
}

pub fn uni_mul(a: &[u64], b: &[u64], p: u64) -> UniPoly {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj != 0 {
                let prod = mulmod(ai, bj, p);
                out[i + j] = if out[i + j] == 0 {
                    prod
                } else {
                    addmod(out[i + j], prod, p)
                };
            }
        }
    }
    uni_trim(out)
}

pub fn uni_eval(f: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in f.iter().rev() {
        acc = addmod(mulmod(acc, x, p), c, p);
    }
    acc
}

pub fn uni_monic(f: &[u64], p: u64) -> UniPoly {
    let t = uni_trim(f.to_vec());
    if t.is_empty() {
        return t;
    }
    let lc = *t.last().unwrap();
    if lc == 1 {
        return t;
    }
    let iv = invmod(lc, p);
    t.into_iter()
        .map(|c| if c == 0 { 0 } else { mulmod(c, iv, p) })
        .collect()
}

pub fn uni_divrem(a: &[u64], b: &[u64], p: u64) -> (UniPoly, UniPoly) {
    let b = uni_trim(b.to_vec());
    assert!(!b.is_empty(), "uni_divrem by zero");
    let mut rem = uni_trim(a.to_vec());
    let db = b.len() - 1;
    if rem.len() < b.len() {
        return (Vec::new(), rem);
    }
    let inv_lb = if b[db] == 1 { 1 } else { invmod(b[db], p) };
    let mut quo = vec![0u64; rem.len() - db];
    while rem.len() >= b.len() && !rem.is_empty() {
        let dr = rem.len() - 1;
        let shift = dr - db;
        let lc = rem[dr];
        let q = if inv_lb == 1 {
            lc
        } else {
            mulmod(lc, inv_lb, p)
        };
        quo[shift] = q;
        rem.pop();
        for i in 0..db {
            if b[i] != 0 {
                rem[shift + i] = submod(rem[shift + i], mulmod(q, b[i], p), p);
            }
        }
        while rem.last() == Some(&0) {
            rem.pop();
        }
    }
    (uni_trim(quo), rem)
}

pub fn uni_gcd(a: &[u64], b: &[u64], p: u64) -> UniPoly {
    let mut x = uni_trim(a.to_vec());
    let mut y = uni_trim(b.to_vec());
    while !y.is_empty() {
        let (_, r) = uni_divrem(&x, &y, p);
        x = y;
        y = r;
    }
    uni_monic(&x, p)
}

fn uni_powmod(mut base: UniPoly, mut exp: u64, modulus: &[u64], p: u64) -> UniPoly {
    let mut acc = vec![1u64];
    let (_, b0) = uni_divrem(&base, modulus, p);
    base = b0;
    while exp > 0 {
        if (exp & 1) == 1 {
            let prod = uni_mul(&acc, &base, p);
            acc = uni_divrem(&prod, modulus, p).1;
        }
        exp >>= 1;
        if exp > 0 {
            let sq = uni_mul(&base, &base, p);
            base = uni_divrem(&sq, modulus, p).1;
        }
    }
    acc
}

/// Purely algebraic deterministic-seed Cantor-Zassenhaus root finder (`O(d^2 log p)`, zero `0..p` scans!).
pub fn cz_rational_roots(poly: &[u64], p: u64) -> Vec<u64> {
    let mut f = uni_monic(poly, p);
    if f.len() <= 1 {
        return Vec::new();
    }
    let mut roots = Vec::new();
    if f[0] == 0 {
        roots.push(0);
        while !f.is_empty() && f[0] == 0 {
            f.remove(0);
        }
    }
    if f.len() <= 1 {
        return roots;
    }
    if f.len() == 2 {
        roots.push(negmod(f[0], p));
        roots.sort_unstable();
        roots.dedup();
        return roots;
    }

    // Split factor `gcd(X^p - X mod f, f)`
    let xp = uni_powmod(vec![0, 1], p, &f, p);
    let xp_minus_x = uni_sub(&xp, &[0, 1], p);
    let g0 = uni_gcd(&f, &xp_minus_x, p);
    if g0.len() <= 1 {
        roots.sort_unstable();
        roots.dedup();
        return roots;
    }

    let mut stack = vec![g0];
    let mut seed: u64 = 0x517C_C1B7_2722_0A95;
    let half_p = (p - 1) / 2;
    while let Some(cur) = stack.pop() {
        let deg = cur.len() - 1;
        if deg == 0 {
            continue;
        }
        if deg == 1 {
            roots.push(negmod(cur[0], p));
            continue;
        }
        if deg == 2 {
            // Quadratic formula via Tonelli-Shanks: `x^2 + b1 x + b0 = 0`
            let b1 = cur[1];
            let b0 = cur[0];
            let disc = submod(mulmod(b1, b1, p), mulmod(4 % p, b0, p), p);
            if let Some(sq) = sqrt_mod_p_det(disc, p) {
                let inv2 = (p + 1) / 2;
                let neg_b1 = negmod(b1, p);
                let r1 = mulmod(addmod(neg_b1, sq, p), inv2, p);
                let r2 = mulmod(submod(neg_b1, sq, p), inv2, p);
                roots.push(r1);
                roots.push(r2);
            }
            continue;
        }
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let shift = (seed % (p - 1)) + 1;
        let lin = vec![shift, 1];
        let h = uni_powmod(lin, half_p, &cur, p);
        let h_m1 = uni_sub(&h, &[1], p);
        let factor = uni_gcd(&cur, &h_m1, p);
        if factor.len() > 1 && factor.len() < cur.len() {
            let (other, _) = uni_divrem(&cur, &factor, p);
            stack.push(factor);
            stack.push(uni_monic(&other, p));
        } else {
            stack.push(cur);
        }
    }

    roots.sort_unstable();
    roots.dedup();
    roots
}

/// Synthetic Horner Taylor shift `f(z + x0)` in `d*(d+1)/2` adds & muls.
pub fn uni_taylor_shift(f: &[u64], x0: u64, p: u64) -> UniPoly {
    if f.is_empty() || x0 == 0 {
        return f.to_vec();
    }
    let mut c = f.to_vec();
    let n = c.len();
    for i in 0..n {
        for j in (i + 1..n).rev() {
            c[j - 1] = addmod(c[j - 1], mulmod(x0, c[j], p), p);
        }
    }
    c
}

/// Barycentric Lagrange interpolation with 1 single Montgomery batch inversion!
pub fn lagrange_interpolate(xs: &[u64], ys: &[u64], p: u64) -> UniPoly {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    if n == 0 {
        return Vec::new();
    }
    let mut master = vec![1u64];
    for &xk in xs {
        master = uni_mul(&master, &[negmod(xk, p), 1], p);
    }
    let mut denoms = vec![1u64; n];
    for k in 0..n {
        let mut prod = 1u64;
        for j in 0..n {
            if j != k {
                prod = mulmod(prod, submod(xs[k], xs[j], p), p);
            }
        }
        denoms[k] = prod;
    }
    let all_idx: Vec<usize> = (0..n).collect();
    montgomery_batch_invert_in_place(&mut denoms, &all_idx, p);
    let mut out = vec![0u64; n];
    let mut quot = vec![0u64; n];
    for k in 0..n {
        if ys[k] == 0 {
            continue;
        }
        let wk = mulmod(ys[k], denoms[k], p);
        let xk = xs[k];
        let mut carry = master[n];
        for d in (0..n).rev() {
            quot[d] = carry;
            carry = addmod(master[d], mulmod(xk, carry, p), p);
        }
        for d in 0..n {
            out[d] = addmod(out[d], mulmod(wk, quot[d], p), p);
        }
    }
    uni_trim(out)
}

// ── Strictly Ordinary Prime-Field Curve Safety Gate (`j != 0, 1728`, CodeQL-Clean Naming) ──

pub type AffinePoint = Option<(u64, u64)>;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OrdinaryCurveSafetyWitness {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub trace: i64,
    pub discriminant: u64,
    pub j_invariant: u64,
    pub frobenius_disc_pos: u128,
    pub min_checked_mov_k: u32,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct VerifiedOrdinaryCurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub trace: i64,
    pub discriminant: u64,
    pub j_invariant: u64,
    pub safety_witness: OrdinaryCurveSafetyWitness,
}

pub fn check_modpoly_2_3_not_0_1728(j: u64, p: u64) -> bool {
    let j = j % p;
    if j == 0
        || j == (1_728 % p)
        || j == (54_000 % p)
        || j == (287_496 % p)
        || addmod(j, 12_288_000 % p, p) == 0
    {
        return false;
    }
    let j2 = mulmod(j, j, p);
    let c1 = mulmod(153_542_016u64 % p, j, p);
    let c0 = 1_790_957_481_984u64 % p;
    submod(submod(j2, c1, p), c0, p) != 0
}

fn count_points_qr_bitset(p: u64, a: u64, b: u64) -> u64 {
    let pu = p as usize;
    let mut qr_words = vec![0u64; pu.div_ceil(64)];
    let half = (p - 1) / 2;
    let mut sq = 1u64;
    let mut step = 3u64 % p;
    for _ in 1..=half {
        qr_words[(sq as usize) >> 6] |= 1u64 << (sq & 63);
        sq += step;
        if sq >= p {
            sq -= p;
        }
        step += 2;
        if step >= p {
            step -= p;
        }
    }
    let mut count = 1u64;
    for x in 0..p {
        let x2 = (((x as u128) * (x as u128)) % (p as u128)) as u64;
        let ax = (((a as u128) * (x as u128)) % (p as u128)) as u64;
        let x3 = (((x2 as u128) * (x as u128)) % (p as u128)) as u64;
        let rhs = (x3 + ax + b) % p;
        if rhs == 0 {
            count += 1;
        } else if ((qr_words[(rhs as usize) >> 6] >> (rhs & 63)) & 1) == 1 {
            count += 2;
        }
    }
    count
}

impl VerifiedOrdinaryCurveFp {
    fn build_from_verified_card(p: u64, a_in: u64, b_in: u64, n: u64) -> Result<Self, String> {
        if !is_prime_u64(p) || p <= 3 {
            return Err(format!("p={p} must be a prime > 3"));
        }
        let a = a_in % p;
        let b = b_in % p;
        let a3 = mulmod(a, mulmod(a, a, p), p);
        let b2 = mulmod(b, b, p);
        let inner = addmod(mulmod(4 % p, a3, p), mulmod(27 % p, b2, p), p);
        if inner == 0 {
            return Err("singular Weierstrass parameters (Delta == 0)".to_string());
        }
        let discriminant = negmod(mulmod(16 % p, inner, p), p);
        let j_num = mulmod(1728 % p, mulmod(4 % p, a3, p), p);
        let j_invariant = mulmod(j_num, invmod(inner, p), p);
        if j_invariant == 0 || j_invariant == (1728 % p) {
            return Err(format!("excluded special j-invariant j={j_invariant}"));
        }
        if !check_modpoly_2_3_not_0_1728(j_invariant, p) {
            return Err(format!(
                "2- or 3-isogenous to j in {{0, 1728}} (j={j_invariant})"
            ));
        }
        if !is_prime_u64(n) {
            return Err(format!("group order n={n} must be prime"));
        }
        if n == p {
            return Err("excluded anomalous curve (n == p)".to_string());
        }
        let t_i128 = (p as i128) + 1 - (n as i128);
        if t_i128 == 0 {
            return Err("excluded supersingular curve (trace == 0)".to_string());
        }
        let t_sq = t_i128.unsigned_abs() * t_i128.unsigned_abs();
        if t_sq > 4 * (p as u128) {
            return Err("group order violates Hasse bound".to_string());
        }
        let frob_disc = 4 * (p as u128) - t_sq;
        if is_perfect_square_u128(frob_disc)
            || (frob_disc.is_multiple_of(3) && is_perfect_square_u128(frob_disc / 3))
        {
            return Err(format!(
                "Tate F_p-isogenous to j in {{0, 1728}} (4p - t^2 = {frob_disc})"
            ));
        }
        let mut pk = ((p as u128) % (n as u128)) as u64;
        for k in 1..=24u32 {
            if pk == 1 {
                return Err(format!("MOV embedding degree k={k} < 25"));
            }
            pk = (((pk as u128) * ((p % n) as u128)) % (n as u128)) as u64;
        }
        let trace = t_i128 as i64;
        let safety_witness = OrdinaryCurveSafetyWitness {
            p,
            a,
            b,
            n,
            trace,
            discriminant,
            j_invariant,
            frobenius_disc_pos: frob_disc,
            min_checked_mov_k: 25,
        };
        Ok(Self {
            p,
            a,
            b,
            n,
            trace,
            discriminant,
            j_invariant,
            safety_witness,
        })
    }

    /// Construct and verify a small-prime (`p <= 100_000`) ordinary curve via exact QR-bitset point counting.
    pub fn new(p: u64, a_in: u64, b_in: u64) -> Result<Self, String> {
        if !is_prime_u64(p) || p <= 3 {
            return Err(format!("p={p} must be a prime > 3"));
        }
        assert!(
            p <= 100_000,
            "use from_hasse_verified_order for large primes p={p}"
        );
        let n = count_points_qr_bitset(p, a_in % p, b_in % p);
        Self::build_from_verified_card(p, a_in, b_in, n)
    }

    /// Construct and verify an arbitrary-size (`p < 2^62`, e.g. 60-bit) strictly ordinary curve in
    /// `O(log n)` operations via Hasse-interval prime-order uniqueness (`[n]G == O` with `2*n > (sqrt(p)+1)^2`,
    /// Theorem 12 of `BmtWslpUnifiedIc.lean`) with ZERO `0..p` scans!
    pub fn from_hasse_verified_order(
        p: u64,
        a_in: u64,
        b_in: u64,
        n: u64,
        gen_g: (u64, u64),
    ) -> Result<Self, String> {
        let curve = Self::build_from_verified_card(p, a_in, b_in, n)?;
        if !curve.on_curve(Some(gen_g)) || gen_g.1 == 0 {
            return Err("generator G must be a non-2-torsion affine point on E".to_string());
        }
        // Theorem 12 Hasse upper bound: `#E(F_p) <= p + 1 + floor(2*sqrt(p)) < 2*n`.
        let mut two_sqrt_p_ceil = ((4u128 * (p as u128)) as f64).sqrt() as u128;
        while two_sqrt_p_ceil * two_sqrt_p_ceil < 4u128 * (p as u128) {
            two_sqrt_p_ceil += 1;
        }
        let hasse_upper = (p as u128) + 1 + two_sqrt_p_ceil;
        if 2u128 * (n as u128) <= hasse_upper {
            return Err(
                "2*n must strictly exceed Hasse upper bound for k=1 uniqueness".to_string(),
            );
        }
        if curve.scalar_mul(Some(gen_g), n).is_some() {
            return Err("[n]G != O: supplied n is not the order of G".to_string());
        }
        Ok(curve)
    }

    pub fn assert_pure_ic_fb_bound(&self, b_size: usize) {
        let limit = (0.48 * (self.n as f64).sqrt()).floor() as usize;
        assert!(
            b_size <= limit,
            "Pure-IC sub-sqrt(n) factor-base gate violated: |B|={b_size} > 0.48*sqrt({})={limit}",
            self.n
        );
    }

    #[inline]
    pub fn eval_rhs(&self, x: u64) -> u64 {
        let p = self.p;
        let x2 = mulmod(x, x, p);
        let x3 = mulmod(x2, x, p);
        let ax = mulmod(self.a, x, p);
        addmod(addmod(x3, ax, p), self.b, p)
    }

    #[inline]
    pub fn on_curve(&self, pt: AffinePoint) -> bool {
        match pt {
            None => true,
            Some((x, y)) => x < self.p && y < self.p && mulmod(y, y, self.p) == self.eval_rhs(x),
        }
    }

    #[inline]
    pub fn neg(&self, pt: AffinePoint) -> AffinePoint {
        pt.map(|(x, y)| (x, if y == 0 { 0 } else { self.p - y }))
    }

    pub fn add(&self, p1: AffinePoint, p2: AffinePoint) -> AffinePoint {
        let p = self.p;
        match (p1, p2) {
            (None, q) => q,
            (q, None) => q,
            (Some((x1, y1)), Some((x2, y2))) => {
                if x1 == x2 {
                    if ((y1 as u128) + (y2 as u128)).is_multiple_of(p as u128) || y1 == 0 {
                        return None;
                    }
                    let num = addmod(mulmod(3 % p, mulmod(x1, x1, p), p), self.a, p);
                    let den = invmod(addmod(y1, y1, p), p);
                    let lam = mulmod(num, den, p);
                    let x3 = submod(submod(mulmod(lam, lam, p), x1, p), x2, p);
                    let y3 = submod(mulmod(lam, submod(x1, x3, p), p), y1, p);
                    Some((x3, y3))
                } else {
                    let num = submod(y2, y1, p);
                    let den = invmod(submod(x2, x1, p), p);
                    let lam = mulmod(num, den, p);
                    let x3 = submod(submod(mulmod(lam, lam, p), x1, p), x2, p);
                    let y3 = submod(mulmod(lam, submod(x1, x3, p), p), y1, p);
                    Some((x3, y3))
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut base: AffinePoint, mut k: u64) -> AffinePoint {
        let mut acc: AffinePoint = None;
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

    /// Batched affine group addition `[p_i + step_pt]` across `T` walk lanes using 1 single Montgomery batch inversion!
    pub fn batch_add_constant(&self, pts: &mut [AffinePoint], step_pt: (u64, u64)) {
        let p = self.p;
        let (sx, sy) = step_pt;
        let mut dx = vec![1u64; pts.len()];
        let mut fast_idx = Vec::with_capacity(pts.len());
        for (i, slot) in pts.iter().enumerate() {
            if let Some((x, _)) = slot {
                if *x != sx {
                    dx[i] = submod(sx, *x, p);
                    fast_idx.push(i);
                }
            }
        }
        montgomery_batch_invert_in_place(&mut dx, &fast_idx, p);
        for (i, slot) in pts.iter_mut().enumerate() {
            match *slot {
                None => *slot = Some(step_pt),
                Some((x, y)) => {
                    if x == sx {
                        *slot = self.add(Some((x, y)), Some(step_pt));
                    } else {
                        let lam = mulmod(submod(sy, y, p), dx[i], p);
                        let x3 = submod(submod(mulmod(lam, lam, p), x, p), sx, p);
                        let y3 = submod(mulmod(lam, submod(x, x3, p), p), y, p);
                        *slot = Some((x3, y3));
                    }
                }
            }
        }
    }
}
