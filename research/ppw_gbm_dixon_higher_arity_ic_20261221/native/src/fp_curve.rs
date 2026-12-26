//! Counted `F_p` arithmetic, algebraic Cantor-Zassenhaus root extraction,
//! fast polynomial interpolation, and programmatic strictly-ordinary prime-field
//! elliptic-curve safety guardrails (`j != 0, 1728`, non-isogenous, sub-`sqrt(n)`).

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

/// RAII panic-safe and nesting-safe counted execution scope.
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
    let pu = p as u128;
    let s = ((a as u128) % pu) + ((b as u128) % pu);
    (if s >= pu { s - pu } else { s }) as u64
}

#[inline]
pub fn submod(a: u64, b: u64, p: u64) -> u64 {
    COUNTING_ACTIVE.with(|act| {
        if act.get() {
            ADDS.with(|c| c.set(c.get() + 1));
        }
    });
    let ar = a % p;
    let br = b % p;
    if ar >= br {
        ar - br
    } else {
        p - (br - ar)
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

#[inline]
fn powmod_uncounted(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = (((acc as u128) * (base as u128)) % (p as u128)) as u64;
        }
        base = (((base as u128) * (base as u128)) % (p as u128)) as u64;
        exp >>= 1;
    }
    acc
}

pub fn powmod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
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

#[inline]
pub fn invmod(a: u64, p: u64) -> u64 {
    let r = a % p;
    assert!(r != 0, "invmod(0, p={p})");
    COUNTING_ACTIVE.with(|act| {
        if act.get() {
            INVS.with(|c| c.set(c.get() + 1));
        }
    });
    powmod_uncounted(r, p - 2, p)
}

/// Deterministic 64-bit Miller-Rabin primality check.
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
    if powmod(r, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}

/// Deterministic Tonelli-Shanks canonical square root in `[0, (p - 1) / 2]` (counted under `with_op_counting`).
pub fn sqrt_mod_p_det(a: u64, p: u64) -> Option<u64> {
    let r0 = a % p;
    if r0 == 0 {
        return Some(0);
    }
    if legendre_symbol(r0, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = powmod(r0, (p + 1) / 4, p);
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
    let mut c = powmod(z, q, p);
    let mut t = powmod(r0, q, p);
    let mut r = powmod(r0, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mulmod(t, t, p);
        while tmp != 1 {
            tmp = mulmod(tmp, tmp, p);
            i += 1;
        }
        let b = powmod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mulmod(b, b, p);
        t = mulmod(t, c, p);
        r = mulmod(r, b, p);
    }
    Some(r.min(p - r))
}

// ── Univariate Polynomials over F_p (ascending degree) & Cantor-Zassenhaus ──

pub type UniPoly = Vec<u64>;

pub fn uni_trim(mut a: UniPoly) -> UniPoly {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}

pub fn uni_eval(a: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in a.iter().rev() {
        acc = addmod(mulmod(acc, x, p), c, p);
    }
    acc
}

pub fn uni_add(a: &[u64], b: &[u64], p: u64) -> UniPoly {
    let len = a.len().max(b.len());
    let mut out = vec![0u64; len];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = addmod(av, bv, p);
    }
    uni_trim(out)
}

pub fn uni_sub(a: &[u64], b: &[u64], p: u64) -> UniPoly {
    let len = a.len().max(b.len());
    let mut out = vec![0u64; len];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = submod(av, bv, p);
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
                out[i + j] = addmod(out[i + j], mulmod(ai, bj, p), p);
            }
        }
    }
    uni_trim(out)
}

pub fn uni_monic(a: &[u64], p: u64) -> UniPoly {
    let t = uni_trim(a.to_vec());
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

pub fn uni_div_rem(a: &[u64], b: &[u64], p: u64) -> (UniPoly, UniPoly) {
    let mut rem = uni_trim(a.to_vec());
    let div = uni_trim(b.to_vec());
    assert!(!div.is_empty(), "polynomial division by zero");
    if rem.len() < div.len() {
        return (Vec::new(), rem);
    }
    let d_deg = div.len() - 1;
    let inv_lc = invmod(div[d_deg], p);
    let mut quo = vec![0u64; rem.len() - d_deg];
    while rem.len() >= div.len() && !rem.is_empty() {
        let shift = rem.len() - div.len();
        let coeff = mulmod(*rem.last().unwrap(), inv_lc, p);
        quo[shift] = coeff;
        for (j, &dj) in div.iter().enumerate() {
            if dj != 0 {
                rem[shift + j] = submod(rem[shift + j], mulmod(coeff, dj, p), p);
            }
        }
        rem = uni_trim(rem);
    }
    (uni_trim(quo), rem)
}

pub fn uni_gcd(a: &[u64], b: &[u64], p: u64) -> UniPoly {
    let mut x = uni_trim(a.to_vec());
    let mut y = uni_trim(b.to_vec());
    while !y.is_empty() {
        let (_, r) = uni_div_rem(&x, &y, p);
        x = y;
        y = r;
    }
    uni_monic(&x, p)
}

pub fn uni_powmod(base: &[u64], mut exp: u64, modulus: &[u64], p: u64) -> UniPoly {
    let mut acc = vec![1u64];
    let (_, mut cur) = uni_div_rem(base, modulus, p);
    while exp > 0 {
        if (exp & 1) == 1 {
            let prod = uni_mul(&acc, &cur, p);
            acc = uni_div_rem(&prod, modulus, p).1;
        }
        exp >>= 1;
        if exp > 0 {
            let sq = uni_mul(&cur, &cur, p);
            cur = uni_div_rem(&sq, modulus, p).1;
        }
    }
    acc
}

pub fn uni_taylor_shift(poly: &[u64], x0: u64, p: u64) -> UniPoly {
    let mut out = poly.to_vec();
    let n = out.len();
    if n <= 1 || x0 % p == 0 {
        return uni_trim(out);
    }
    let x0 = x0 % p;
    for k in 0..(n - 1) {
        for i in (k..(n - 1)).rev() {
            out[i] = addmod(out[i], mulmod(x0, out[i + 1], p), p);
        }
    }
    uni_trim(out)
}

/// Purely algebraic Cantor-Zassenhaus `F_p`-rational root finder (`gcd(f, X^p - X)` + EDF).
/// Zero `0..p` field scans.
pub fn cz_rational_roots(f_in: &[u64], p: u64) -> Vec<u64> {
    let f = uni_monic(f_in, p);
    if f.len() <= 1 {
        return Vec::new();
    }
    if f.len() == 2 {
        return vec![negmod(f[0], p)];
    }
    // Extract squarefree F_p-linear product g(X) = gcd(f(X), X^p - X).
    let xp_mod_f = uni_powmod(&[0, 1], p, &f, p);
    let xp_minus_x = uni_sub(&xp_mod_f, &[0, 1], p);
    let g0 = uni_gcd(&f, &xp_minus_x, p);
    if g0.len() <= 1 {
        return Vec::new();
    }
    let mut roots = Vec::with_capacity(g0.len() - 1);
    let mut stack = vec![g0];
    let mut seed = 0x517C_C1B7_2722_0A95u64 ^ p;
    let half_p = (p - 1) / 2;
    while let Some(cur) = stack.pop() {
        let deg = cur.len().saturating_sub(1);
        if deg == 0 {
            continue;
        }
        if deg == 1 {
            roots.push(negmod(cur[0], p));
            continue;
        }
        if deg == 2 {
            // Quadratic formula over F_p.
            let b = cur[1];
            let c = cur[0];
            let disc = submod(mulmod(b, b, p), mulmod(4 % p, c, p), p);
            let s =
                sqrt_mod_p_det(disc, p).expect("split quadratic must have F_p discriminant root");
            let inv2 = invmod(2, p);
            let r1 = mulmod(submod(s, b, p), inv2, p);
            let r2 = mulmod(submod(negmod(s, p), b, p), inv2, p);
            roots.push(r1);
            if r2 != r1 {
                roots.push(r2);
            }
            continue;
        }
        // Equal-degree splitting via gcd(cur(X), (X + shift)^((p-1)/2) - 1).
        loop {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            let shift = seed % p;
            let pw = uni_powmod(&[shift, 1], half_p, &cur, p);
            let cand = uni_sub(&pw, &[1], p);
            let factor = uni_gcd(&cur, &cand, p);
            let fdeg = factor.len().saturating_sub(1);
            if fdeg > 0 && fdeg < deg {
                let (other, _) = uni_div_rem(&cur, &factor, p);
                stack.push(uni_monic(&factor, p));
                stack.push(uni_monic(&other, p));
                break;
            }
        }
    }
    roots.sort_unstable();
    roots.dedup();
    roots
}

/// Fast Lagrange interpolation of `(xs[k], ys[k])` for `k = 0..n` over `F_p` using barycentric weights.
pub fn lagrange_interpolate(xs: &[u64], ys: &[u64], p: u64) -> UniPoly {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    if n == 0 {
        return Vec::new();
    }
    // Master product M(T) = prod_{k=0}^{n-1} (T - xs[k]).
    let mut master = vec![1u64];
    for &xk in xs {
        master = uni_mul(&master, &[negmod(xk, p), 1], p);
    }
    // Derivative M'(xs[k]) evaluated at each node -> batch inversion!
    let m_deriv: UniPoly = if master.len() <= 1 {
        Vec::new()
    } else {
        master[1..]
            .iter()
            .enumerate()
            .map(|(idx, &c)| mulmod(((idx + 1) as u64) % p, c, p))
            .collect()
    };
    let denoms: Vec<u64> = xs.iter().map(|&xk| uni_eval(&m_deriv, xk, p)).collect();
    // Montgomery batch inversion on denoms.
    let mut pref = Vec::with_capacity(n);
    let mut acc = 1u64;
    for &d in &denoms {
        pref.push(acc);
        acc = mulmod(acc, d, p);
    }
    let mut inv_acc = invmod(acc, p);
    let mut weights = vec![0u64; n];
    for k in (0..n).rev() {
        let inv_dk = mulmod(inv_acc, pref[k], p);
        inv_acc = mulmod(inv_acc, denoms[k], p);
        weights[k] = mulmod(ys[k], inv_dk, p);
    }
    // Synthetic division of master by (T - xs[k]) accumulated with weights[k].
    let mut out = vec![0u64; n];
    let mut quot = vec![0u64; n];
    for k in 0..n {
        let wk = weights[k];
        if wk == 0 {
            continue;
        }
        let xk = xs[k];
        let mut carry = master[n]; // 1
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

// ── Strictly Ordinary Prime-Field Curve Safety Gate (`j != 0, 1728`) ──

pub type AffinePoint = Option<(u64, u64)>;

/// Machine-checked safety witness for a strictly ordinary non-special prime-field curve.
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
pub struct CertifiedOrdinaryCurveFp {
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

impl CertifiedOrdinaryCurveFp {
    fn build_from_verified_card(p: u64, a_in: u64, b_in: u64, n: u64) -> Result<Self, String> {
        if !is_prime_u64(p) || p <= 3 {
            return Err(format!("p={p} must be a prime > 3"));
        }
        let a = a_in % p;
        let b = b_in % p;
        let four_a3 = mulmod(4 % p, mulmod(a, mulmod(a, a, p), p), p);
        let twentyseven_b2 = mulmod(27 % p, mulmod(b, b, p), p);
        let denom = addmod(four_a3, twentyseven_b2, p);
        let disc = negmod(mulmod(16 % p, denom, p), p);
        if disc == 0 || denom == 0 {
            return Err(format!("singular curve Delta == 0 mod {p}"));
        }
        let j_inv = mulmod(mulmod(1_728 % p, four_a3, p), invmod(denom, p), p);
        if j_inv == 0 || j_inv == (1_728 % p) {
            return Err(format!("excluded special j-invariant j={j_inv} mod {p}"));
        }
        if !check_modpoly_2_3_not_0_1728(j_inv, p) {
            return Err(format!(
                "excluded curve 2- or 3-isogenous to j in {{0, 1728}} (j={j_inv} mod {p})"
            ));
        }
        if !is_prime_u64(n) {
            return Err(format!("group order n={n} is not prime"));
        }
        if n == p {
            return Err(format!("excluded anomalous curve n == p == {p}"));
        }
        let trace_i128 = (p as i128) + 1 - (n as i128);
        let trace = trace_i128 as i64;
        if trace_i128 == 0 || trace_i128.unsigned_abs().is_multiple_of(p as u128) {
            return Err(format!("excluded supersingular curve t={trace} mod {p}"));
        }
        let four_p = 4u128 * (p as u128);
        let t2 = (trace_i128 * trace_i128) as u128;
        if t2 >= four_p {
            return Err("Hasse bound violated".to_string());
        }
        let d_pos = four_p - t2;
        if is_perfect_square_u128(d_pos)
            || (d_pos.is_multiple_of(3) && is_perfect_square_u128(d_pos / 3))
        {
            return Err(format!(
                "excluded curve Tate F_p-isogenous to j in {{0, 1728}} (4p - t^2 = {d_pos})"
            ));
        }
        let max_k = 25u32.min((n - 2).min(25) as u32);
        let mut acc = 1u64;
        for k in 1..=max_k {
            acc = (((acc as u128) * ((p % n) as u128)) % (n as u128)) as u64;
            if acc == 1 {
                return Err(format!("low MOV embedding degree k={k} <= {max_k}"));
            }
        }
        let safety_witness = OrdinaryCurveSafetyWitness {
            p,
            a,
            b,
            n,
            trace,
            discriminant: disc,
            j_invariant: j_inv,
            frobenius_disc_pos: d_pos,
            min_checked_mov_k: max_k,
        };
        Ok(Self {
            p,
            a,
            b,
            n,
            trace,
            discriminant: disc,
            j_invariant: j_inv,
            safety_witness,
        })
    }

    pub fn new(p: u64, a_in: u64, b_in: u64) -> Result<Self, String> {
        if !is_prime_u64(p) || p <= 3 {
            return Err(format!("p={p} must be a prime > 3"));
        }
        if p > 2_000_000 {
            return Err(format!(
                "p={p} exceeds toy QR census cap; use from_hasse_verified_order for M31/large primes"
            ));
        }
        let n = count_points_qr_bitset(p, a_in % p, b_in % p);
        Self::build_from_verified_card(p, a_in, b_in, n)
    }

    /// Admit M31 (`p = 2147483647`) and arbitrary 60-bit strictly ordinary prime-order curves in
    /// `O(log n)` operations via Hasse-interval prime-order uniqueness (`[n]G == O` and `2*n > p + 1 + ceil(2*sqrt(p))`)
    /// without any `0..p` census or QR bitset!
    pub fn from_hasse_verified_order(
        p: u64,
        a_in: u64,
        b_in: u64,
        n: u64,
        gen_g: (u64, u64),
    ) -> Result<Self, String> {
        let curve = Self::build_from_verified_card(p, a_in, b_in, n)?;
        if !curve.on_curve(Some(gen_g)) || (gen_g.1 % p) == 0 {
            return Err("generator G must be a non-2-torsion affine point on E".to_string());
        }
        let mut two_sqrt_p_ceil = ((4u128 * (p as u128)) as f64).sqrt() as u128;
        while two_sqrt_p_ceil * two_sqrt_p_ceil < 4u128 * (p as u128) {
            two_sqrt_p_ceil += 1;
        }
        let hasse_upper = (p as u128) + 1 + two_sqrt_p_ceil;
        if 2u128 * (n as u128) <= hasse_upper {
            return Err("2*n must exceed Hasse upper bound for k=1 uniqueness".to_string());
        }
        if curve.scalar_mul(Some(gen_g), n).is_some() {
            return Err("[n]G != O: supplied n is not the order of G".to_string());
        }
        Ok(curve)
    }

    pub fn assert_pure_ic_fb_bound(&self, b_size: usize) {
        let lim = 0.48 * (self.n as f64).sqrt();
        assert!(
            (b_size as f64) < lim,
            "factor base |B|={b_size} violates Pure-IC sub-sqrt gate |B| < 0.48*sqrt({}) = {lim:.2}",
            self.n
        );
    }

    #[inline]
    pub fn eval_rhs(&self, x: u64) -> u64 {
        let x = x % self.p;
        let x2 = (((x as u128) * (x as u128)) % (self.p as u128)) as u64;
        let x3 = (((x2 as u128) * (x as u128)) % (self.p as u128)) as u64;
        let ax = (((self.a as u128) * (x as u128)) % (self.p as u128)) as u64;
        (x3 + ax + self.b) % self.p
    }

    pub fn on_curve(&self, pt: AffinePoint) -> bool {
        match pt {
            None => true,
            Some((x, y)) => {
                let lhs =
                    (((y % self.p) as u128) * ((y % self.p) as u128) % (self.p as u128)) as u64;
                lhs == self.eval_rhs(x)
            }
        }
    }

    pub fn neg(&self, pt: AffinePoint) -> AffinePoint {
        pt.map(|(x, y)| (x % self.p, negmod(y, self.p)))
    }

    pub fn add(&self, p1: AffinePoint, p2: AffinePoint) -> AffinePoint {
        let (Some((x1_in, y1_in)), Some((x2_in, y2_in))) = (p1, p2) else {
            return p1.or(p2);
        };
        let p = self.p;
        let x1 = x1_in % p;
        let y1 = y1_in % p;
        let x2 = x2_in % p;
        let y2 = y2_in % p;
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

    pub fn first_generator(&self) -> (u64, u64) {
        for x in 1..self.p {
            if let Some(y) = sqrt_mod_p_det(self.eval_rhs(x), self.p) {
                if y != 0 {
                    let pt = (x, y);
                    assert!(self.scalar_mul(Some(pt), self.n).is_none());
                    return pt;
                }
            }
        }
        panic!("no generator found on E(F_{})", self.p);
    }
}
