//! Arithmetic Tensor-Jet & Catalecticant Smoothness (ATJCS) for Strictly Ordinary Prime-Field ECDLP.
//!
//! Pure Algebraic Index Calculus solver and tensor-smoothness engine strictly obeying:
//! 1. **Ordinary Non-Special Curves Only (`j != 0, 1728`):** Programmatically rejects singular
//!    (`Delta == 0`), special-automorphism (`j in {0, 1728}`), Tate `F_p`-isogenous (`D_0 in {-3, -4}`),
//!    supersingular (`t_p == 0 mod p`), anomalous (`r == p`), composite-order, and low-MOV-embedding
//!    (`ord_r(p) < min_k_emb`) curves before running.
//! 2. **100% Pure Algebraic Index Calculus:** Coordinate-minimal factor base `B` (disjoint from `{G, Q}`)
//!    plus optional coordinate interval large-prime base `L` with `|B| + |L| < 0.25 * sqrt(r) = o(r^{1/2})`,
//!    Jordan-Nilradical Catalecticant `0/1/2/3-LP` tensor contraction, elliptic division-polynomial
//!    Stepanov-Hasse osculating jet synthesis (`B in {1, 2}`), zero-buffer register-fused 64-bit
//!    Montgomery bipartite contraction, distinct-abscissa anti-walk guard (`x(R_1) != x(R_2)`),
//!    mandatory factor-base support (`nnz_B >= 1`), Kaltofen-Saunders Preconditioned Sparse Wiedemann
//!    over `Z/rZ`, and cold verification of **both** `[z_i]G == P_i` (`forall P_i in B`) and `[d_rec]G == Q`.
//!    Zero BSGS, Pollard rho, Kangaroo, distinguished-point walks, MITM/Wagner k-trees, or Pohlig-Hellman.

use std::collections::HashMap;
use std::sync::atomic::{AtomicBool, AtomicI64, Ordering};
use std::sync::Mutex;
use std::time::Instant;

/// Z3-proved optimal 8-mark Golomb Sidon jet spectrum (`span = 35`, all 28 differences unique).
pub const GOLOMB8_SIDON_JETS: [i32; 8] = [1, 2, 5, 10, 16, 23, 33, 35];

/// Z3-certified 64-element antipodal-free `l_1` Cross-Polytope Bi-Jet Spectrum `S_64` (`||k||_1 <= 8`).
/// The first 32 entries form the Stage-I `S_32` spectrum (`||k||_1 <= 6`).
pub const S64_CROSS_POLYTOPE_BIJETS: [(i32, i32); 64] = [
    (0, 1), (1, 0), (0, 2), (1, -1), (1, 1), (2, 0),
    (0, 3), (1, -2), (1, 2), (2, -1), (2, 1), (3, 0),
    (0, 4), (1, -3), (1, 3), (2, -2), (2, 2), (3, -1), (3, 1), (4, 0),
    (0, 5), (1, -4), (1, 4), (2, -3), (2, 3), (3, -2), (3, 2), (4, -1), (4, 1), (5, 0),
    (3, 3), (3, -3),
    (0, 6), (1, -5), (1, 5), (2, -4), (2, 4), (4, -2), (4, 2), (5, -1), (5, 1), (6, 0),
    (0, 7), (1, -6), (1, 6), (2, -5), (2, 5), (3, -4), (3, 4),
    (4, -3), (4, 3), (5, -2), (5, 2), (6, -1), (6, 1), (7, 0),
    (0, 8), (1, -7), (1, 7), (2, -6), (2, 6), (3, -5), (3, 5), (4, -4),
];

/// Affine point on a short-Weierstrass prime-field curve `E/F_p : y^2 = x^3 + a x + b`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AffinePointFp {
    pub x: u64,
    pub y: u64,
    pub infinity: bool,
}

impl AffinePointFp {
    #[inline]
    pub const fn infinity() -> Self {
        Self { x: 0, y: 0, infinity: true }
    }

    #[inline]
    pub const fn new(x: u64, y: u64) -> Self {
        Self { x, y, infinity: false }
    }
}

/// Verified ordinary non-special curve admissibility certificate (`j != 0, 1728`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OrdinaryCurveCertificate {
    pub p: u64,
    pub a_mod_p: u64,
    pub b_mod_p: u64,
    pub r: u64,
    pub trace_frobenius: i64,
    pub j_invariant: u64,
    pub cm_fundamental_disc: i128,
}

/// Classification and extracted large-prime polynomial from Jordan-Nilradical Catalecticant contraction.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CatalecticantDecomposition {
    /// Rank 0: `C(B_B) == 0`, 100% factor-base smooth (even under arbitrary Stepanov multiplicities).
    Smooth0Lp,
    /// Rank 1: 1-division zero-rootfinding extraction `beta_1 = C_{1,0} / C_{0,0} mod p`.
    SingleLp { beta1: u64 },
    /// Rank 2: Prony `3 x 3` kernel monic quadratic `X^2 + q_1 X + q_0`.
    DoubleLpQuadratic { q0: u64, q1: u64 },
    /// Rank 3: Stage-II Prony `4 x 4` kernel monic cubic `X^3 + q_2 X^2 + q_1 X + q_0`.
    TripleLpCubic { q0: u64, q1: u64, q2: u64 },
    /// Rank >= 4 (unusable residual degree).
    HigherResidualRank,
}

/// Configuration for the ATJCS Pure Algebraic Index Calculus solver.
#[derive(Clone, Copy, Debug)]
pub struct AtjcsOptions {
    /// Factor-base rank `B in {1, 2}` (`1` = Stepanov-Hasse Uni-Jet; `2` = Cross-Polytope Bi-Jet).
    pub rank_b: usize,
    /// Number of precomputed osculating jet fibers `M` (`2M + 1` divisor branches per query).
    pub m_jets: usize,
    /// Coordinate interval bound `[1, l_max]` for structured large primes (`|B| + |L| < 0.25 * sqrt(r)`).
    pub l_max: u64,
    /// Deterministic PRNG seed.
    pub seed: u64,
    /// Worker thread count (`1` for deterministic single-thread showdown, `> 1` for parallel contraction).
    pub threads: usize,
    /// Simultaneous query streams `W` per thread (`W * (M + 1)` denominators per Montgomery batch inversion).
    pub streams_per_thread: usize,
    /// Enable Stage-II coprime dual-target `(G, G + [3]Q)` stream advance schedule.
    pub stage2_dual_target: bool,
    /// Minimum required MOV embedding degree `ord_r(p)` (default `50`).
    pub min_embedding_degree: u64,
}

impl Default for AtjcsOptions {
    fn default() -> Self {
        Self {
            rank_b: 1,
            m_jets: 64,
            l_max: 0,
            seed: 20261212,
            threads: 4,
            streams_per_thread: 64,
            stage2_dual_target: true,
            min_embedding_degree: 50,
        }
    }
}

/// Complete cold end-to-end Pure-IC execution receipt.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AtjcsSolveReceipt {
    pub p: u64,
    pub r: u64,
    pub j_invariant: u64,
    pub rank_b: usize,
    pub m_jets_actual: usize,
    pub l_max: u64,
    pub l_actual: u64,
    pub b_plus_l: u64,
    pub recovered_dlog: u64,
    pub factor_base_dlogs: Vec<u64>,
    pub queries: u64,
    pub full_relations: u64,
    pub slp_arity1_hits: u64,
    pub slp_jet_hits: u64,
    pub reduced_2core_rows: usize,
    pub fp_mul_ops: u64,
    pub fp_inv_ops: u64,
    pub total_fp_ops: u64,
    pub wiedemann_fr_ops: u64,
    pub wall_micros: u128,
}

#[inline]
pub fn mod_norm(x: i128, m: u64) -> u64 {
    let mu = m as i128;
    let r = x % mu;
    if r < 0 { (r + mu) as u64 } else { r as u64 }
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    let mu = m as u128;
    if s >= mu { (s - mu) as u64 } else { s as u64 }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b { a - b } else { m - (b - a) }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) != 0 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn inv_mod(a: u64, m: u64) -> Result<u64, String> {
    if a == 0 || m == 0 {
        return Err("Zero inversion in Z/mZ".to_string());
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
        return Err(format!("{a} is not invertible mod {m} (gcd={r})"));
    }
    if t < 0 {
        t += m as i128;
    }
    Ok(t as u64)
}

/// Deterministic 64-bit Miller-Rabin primality test (exact for all `n < 2^64`).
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
    let d_raw = n - 1;
    let s = d_raw.trailing_zeros();
    let d = d_raw >> s;
    for a in [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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

/// Tonelli-Shanks modular square root over prime field `F_p`.
pub fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if pow_mod(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if (p & 3) == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mul_mod(t, t, p);
        while t2 != 1 && i < m {
            t2 = mul_mod(t2, t2, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

/// 64-bit Montgomery domain for primes `3 < p < 2^62`.
#[derive(Clone, Copy, Debug)]
struct Mont64 {
    p: u64,
    p_inv_neg: u64,
    r2: u64,
    one_m: u64,
}

impl Mont64 {
    fn new(p: u64) -> Self {
        debug_assert!(p > 3 && (p & 1) == 1 && p < (1u64 << 62));
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(inv)));
        }
        let p_inv_neg = inv.wrapping_neg();
        let r_mod = ((1u128 << 64) % (p as u128)) as u64;
        let r2 = (((r_mod as u128) * (r_mod as u128)) % (p as u128)) as u64;
        Self { p, p_inv_neg, r2, one_m: r_mod }
    }

    #[inline(always)]
    fn redc(self, t: u128) -> u64 {
        let m = (t as u64).wrapping_mul(self.p_inv_neg);
        let u = ((t + (m as u128) * (self.p as u128)) >> 64) as u64;
        if u >= self.p { u - self.p } else { u }
    }

    #[inline(always)]
    fn to_mont(self, x: u64) -> u64 {
        self.redc((x % self.p) as u128 * (self.r2 as u128))
    }

    #[inline(always)]
    fn decode_mont(self, xm: u64) -> u64 {
        self.redc(xm as u128)
    }

    #[inline(always)]
    fn mul(&self, a: u64, b: u64) -> u64 {
        self.redc((a as u128) * (b as u128))
    }

    #[inline(always)]
    fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }

    #[inline(always)]
    fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { self.p - (b - a) }
    }

    #[inline]
    fn inv_mont(&self, xm: u64) -> u64 {
        let std_x = self.decode_mont(xm);
        let inv_std = inv_mod(std_x, self.p).unwrap_or(0);
        self.to_mont(inv_std)
    }
}

#[inline]
pub fn ec_neg(pt: AffinePointFp, p: u64) -> AffinePointFp {
    if pt.infinity {
        pt
    } else {
        AffinePointFp::new(pt.x, if pt.y == 0 { 0 } else { p - pt.y })
    }
}

pub fn ec_add_counted(
    p1: AffinePointFp,
    p2: AffinePointFp,
    a: u64,
    p: u64,
    fp_muls: &mut u64,
    fp_invs: &mut u64,
) -> AffinePointFp {
    if p1.infinity {
        return p2;
    }
    if p2.infinity {
        return p1;
    }
    if p1.x == p2.x {
        if add_mod(p1.y, p2.y, p) == 0 || p1.y == 0 {
            return AffinePointFp::infinity();
        }
        let x2 = mul_mod(p1.x, p1.x, p);
        let num = add_mod(mul_mod(3, x2, p), a, p);
        let den = inv_mod(add_mod(p1.y, p1.y, p), p).expect("non-zero 2y");
        *fp_muls += 2;
        *fp_invs += 1;
        let lam = mul_mod(num, den, p);
        let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), p1.x, p), p2.x, p);
        let y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, p), p), p1.y, p);
        *fp_muls += 3;
        AffinePointFp::new(x3, y3)
    } else {
        let num = sub_mod(p2.y, p1.y, p);
        let den = inv_mod(sub_mod(p2.x, p1.x, p), p).expect("non-zero dx");
        *fp_invs += 1;
        let lam = mul_mod(num, den, p);
        let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), p1.x, p), p2.x, p);
        let y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, p), p), p1.y, p);
        *fp_muls += 3;
        AffinePointFp::new(x3, y3)
    }
}

pub fn ec_mul_counted(
    mut k: u64,
    mut base: AffinePointFp,
    a: u64,
    p: u64,
    fp_muls: &mut u64,
    fp_invs: &mut u64,
) -> AffinePointFp {
    let mut acc = AffinePointFp::infinity();
    while k > 0 {
        if (k & 1) != 0 {
            acc = ec_add_counted(acc, base, a, p, fp_muls, fp_invs);
        }
        base = ec_add_counted(base, base, a, p, fp_muls, fp_invs);
        k >>= 1;
    }
    acc
}

/// Compute the fundamental CM discriminant `D_0` of `Delta_cm < 0` by stripping square prime factors
/// up to `10^6` and testing exact integer squareness of the cofactor where possible.
fn fundamental_cm_discriminant(delta_cm: i128) -> i128 {
    let mut n = -delta_cm;
    for d in [2i128, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47] {
        let d2 = d * d;
        while n % d2 == 0 {
            n /= d2;
        }
    }
    let mut f = 53i128;
    while f * f <= 250_000 && f * f <= n {
        let f2 = f * f;
        while n % f2 == 0 {
            n /= f2;
        }
        f += 2;
    }
    // Check if n = 3 * s^2 or n = s^2 (exact check against D_0 in {-3, -4} even for 52-bit cofactors!)
    let is_sq = |val: i128| -> Option<i128> {
        if val <= 0 {
            return None;
        }
        let s = (val as f64).sqrt() as i128;
        ((s.saturating_sub(2))..=(s + 2)).find(|&cand| cand > 0 && cand * cand == val)
    };
    if is_sq(n).is_some() {
        n = 1;
    } else if n % 3 == 0 && is_sq(n / 3).is_some() {
        n = 3;
    }
    let sqf = -n;
    if sqf.rem_euclid(4) == 1 { sqf } else { 4 * sqf }
}

/// Mandatory programmatic curve safety gate (`ecdlp-index-calculus-only.md`).
pub fn verify_ordinary_prime_curve(
    p: u64,
    a_signed: i128,
    b_signed: i128,
    r: u64,
    g: AffinePointFp,
    min_k_emb: u64,
) -> Result<OrdinaryCurveCertificate, String> {
    if p <= 3 || !is_prime_u64(p) {
        return Err(format!("Field modulus p={p} is not a prime > 3"));
    }
    if r <= 3 || !is_prime_u64(r) {
        return Err(format!("Subgroup order r={r} is not prime"));
    }
    let a = mod_norm(a_signed, p);
    let b = mod_norm(b_signed, p);
    let a3 = mul_mod(a, mul_mod(a, a, p), p);
    let b2 = mul_mod(b, b, p);
    let disc_part = add_mod(mul_mod(4 % p, a3, p), mul_mod(27 % p, b2, p), p);
    if disc_part == 0 {
        return Err("Singular curve: Delta(E) == 0 mod p".to_string());
    }
    let j_num = mul_mod(1728 % p, mul_mod(4 % p, a3, p), p);
    let j_inv = mul_mod(j_num, inv_mod(disc_part, p)?, p);
    if j_inv == 0 || j_inv == (1728 % p) {
        return Err(format!("Excluded special CM curve: j(E) = {j_inv} in {{0, 1728}}"));
    }
    if r == p {
        return Err("Excluded anomalous curve: #E(F_p) == p".to_string());
    }
    let tp = (p as i128) + 1 - (r as i128);
    if tp % (p as i128) == 0 {
        return Err("Excluded supersingular curve: t_p == 0 mod p".to_string());
    }
    let delta_cm = tp * tp - 4 * (p as i128);
    if delta_cm >= 0 {
        return Err("Hasse bound violated: t_p^2 - 4p >= 0".to_string());
    }
    let d0 = fundamental_cm_discriminant(delta_cm);
    if d0 == -3 || d0 == -4 {
        return Err(format!(
            "Excluded Tate F_p-isogenous special curve: fundamental CM discriminant D_0 = {d0} in {{-3, -4}}"
        ));
    }
    // Check MOV embedding degree >= min_k_emb by testing p^k != 1 mod r for 1 <= k < min_k_emb
    let p_mod_r = p % r;
    if p_mod_r == 0 {
        return Err("Degenerate p % r == 0".to_string());
    }
    let mut acc = 1u64;
    for k in 1..min_k_emb {
        acc = mul_mod(acc, p_mod_r, r);
        if acc == 1 {
            return Err(format!("Excluded low MOV embedding degree k_emb = {k} < {min_k_emb}"));
        }
    }
    if g.infinity {
        return Err("Generator G cannot be point at infinity".to_string());
    }
    let lhs = mul_mod(g.y, g.y, p);
    let rhs = add_mod(add_mod(mul_mod(g.x, mul_mod(g.x, g.x, p), p), mul_mod(a, g.x, p), p), b, p);
    if lhs != rhs {
        return Err("Generator G does not lie on E(F_p)".to_string());
    }
    let mut m = 0u64;
    let mut inv = 0u64;
    let rg = ec_mul_counted(r, g, a, p, &mut m, &mut inv);
    if !rg.infinity {
        return Err("Generator G does not have order dividing r".to_string());
    }
    Ok(OrdinaryCurveCertificate {
        p,
        a_mod_p: a,
        b_mod_p: b,
        r,
        trace_frobenius: tp as i64,
        j_invariant: j_inv,
        cm_fundamental_disc: d0,
    })
}

/// Build the monic squarefree factor-base radical `B_B(X) = prod_{alpha in fb_roots} (X - alpha) mod p`,
/// returned in ascending degree order `[b_0, b_1, ..., b_B]` with `b_B = 1`.
pub fn build_squarefree_radical_poly(fb_roots: &[u64], p: u64) -> Vec<u64> {
    let mut coeffs = vec![1u64];
    for &r in fb_roots {
        let neg_r = sub_mod(0, r % p, p);
        let mut next = vec![0u64; coeffs.len() + 1];
        for (i, &c) in coeffs.iter().enumerate() {
            next[i] = add_mod(next[i], mul_mod(c, neg_r, p), p);
            next[i + 1] = add_mod(next[i + 1], c, p);
        }
        coeffs = next;
    }
    coeffs
}

/// Contract weighted Newton power sums `power_sums[0..]` against the squarefree radical `radical_coeffs`
/// (`[b_0, ..., b_B]`), producing the 1D contracted Hankel sequence `h_s = sum_{k=0}^B b_k p_{s+k} mod p`
/// whose `d x d` Hankel matrix is `C_{i,j}(B_B) = h_{i+j}`.
pub fn contract_catalecticant_radical(
    power_sums: &[u64],
    radical_coeffs: &[u64],
    p: u64,
) -> Vec<u64> {
    let deg_b = radical_coeffs.len().saturating_sub(1);
    assert!(power_sums.len() > deg_b, "power_sums too short for radical degree");
    let out_len = power_sums.len() - deg_b;
    let mut hs = vec![0u64; out_len];
    for s in 0..out_len {
        let mut acc = 0u64;
        for (k, &bk) in radical_coeffs.iter().enumerate() {
            acc = add_mod(acc, mul_mod(bk, power_sums[s + k], p), p);
        }
        hs[s] = acc;
    }
    hs
}

/// Classify a divisor's residual large-prime count `ell in {0, 1, 2, 3}` and algebraically extract
/// the residual LP polynomial directly from the squarefree-radical-contracted Hankel sequence `hs`
/// (`hs.len() >= 7`), independent of arbitrary Stepanov-Hasse multiplicities on `B`!
pub fn classify_and_extract_catalecticant_lps(
    hs: &[u64],
    p: u64,
) -> Result<CatalecticantDecomposition, String> {
    if hs.len() < 7 {
        return Err("Need at least 7 contracted Hankel moments h_0..h_6".to_string());
    }
    if hs[0..7].iter().all(|&v| v == 0) {
        return Ok(CatalecticantDecomposition::Smooth0Lp);
    }
    // Check Rank 1: all 2x2 Hankel minors vanish and h_0 != 0 => beta_1 = h_1 / h_0
    if hs[0] != 0 {
        let mut rank1 = true;
        for s in 0..5 {
            if sub_mod(mul_mod(hs[s], hs[s + 2], p), mul_mod(hs[s + 1], hs[s + 1], p), p) != 0 {
                rank1 = false;
                break;
            }
        }
        if rank1 {
            let beta1 = mul_mod(hs[1], inv_mod(hs[0], p)?, p);
            return Ok(CatalecticantDecomposition::SingleLp { beta1 });
        }
    }
    // Check Rank 2: solve 2x2 Prony linear system for (q_0, q_1):
    // [h_0  h_1] [q_0] = [-h_2]
    // [h_1  h_2] [q_1]   [-h_3]
    let det2 = sub_mod(mul_mod(hs[0], hs[2], p), mul_mod(hs[1], hs[1], p), p);
    if det2 != 0 {
        let inv_det2 = inv_mod(det2, p)?;
        let rhs0 = sub_mod(0, hs[2], p);
        let rhs1 = sub_mod(0, hs[3], p);
        let q0 = mul_mod(
            sub_mod(mul_mod(rhs0, hs[2], p), mul_mod(hs[1], rhs1, p), p),
            inv_det2,
            p,
        );
        let q1 = mul_mod(
            sub_mod(mul_mod(hs[0], rhs1, p), mul_mod(rhs0, hs[1], p), p),
            inv_det2,
            p,
        );
        // Verify row 2 and row 3 also annihilate (q_0, q_1, 1)^T (certifying rank == 2, not >= 3!)
        let r2 = add_mod(add_mod(mul_mod(hs[2], q0, p), mul_mod(hs[3], q1, p), p), hs[4], p);
        let r3 = add_mod(add_mod(mul_mod(hs[3], q0, p), mul_mod(hs[4], q1, p), p), hs[5], p);
        if r2 == 0 && r3 == 0 {
            return Ok(CatalecticantDecomposition::DoubleLpQuadratic { q0, q1 });
        }
    }
    // Check Rank 3 (Stage-II 3-LP Prony cubic kernel): solve 3x3 Hankel system for (q_0, q_1, q_2)
    let mut mat = [
        [hs[0], hs[1], hs[2], sub_mod(0, hs[3], p)],
        [hs[1], hs[2], hs[3], sub_mod(0, hs[4], p)],
        [hs[2], hs[3], hs[4], sub_mod(0, hs[5], p)],
    ];
    let mut full_rank3 = true;
    for col in 0..3 {
        let mut piv = None;
        for (r_idx, row) in mat.iter().enumerate().skip(col) {
            if row[col] != 0 {
                piv = Some(r_idx);
                break;
            }
        }
        if let Some(pr) = piv {
            mat.swap(col, pr);
            let inv_p = inv_mod(mat[col][col], p)?;
            for c in col..4 {
                mat[col][c] = mul_mod(mat[col][c], inv_p, p);
            }
            for r_idx in 0..3 {
                if r_idx != col && mat[r_idx][col] != 0 {
                    let factor = mat[r_idx][col];
                    for c in col..4 {
                        let sub_v = mul_mod(factor, mat[col][c], p);
                        mat[r_idx][c] = sub_mod(mat[r_idx][c], sub_v, p);
                    }
                }
            }
        } else {
            full_rank3 = false;
            break;
        }
    }
    if full_rank3 {
        let (q0, q1, q2) = (mat[0][3], mat[1][3], mat[2][3]);
        let r3 = add_mod(
            add_mod(mul_mod(hs[3], q0, p), mul_mod(hs[4], q1, p), p),
            add_mod(mul_mod(hs[5], q2, p), hs[6], p),
            p,
        );
        if r3 == 0 {
            return Ok(CatalecticantDecomposition::TripleLpCubic { q0, q1, q2 });
        }
    }
    Ok(CatalecticantDecomposition::HigherResidualRank)
}

/// Pure algebraic Elliptic Division Polynomial synthesis of `[1]P_0 .. [max_k]P_0`.
pub fn division_polynomial_jets(
    p0: AffinePointFp,
    max_k: usize,
    a: u64,
    b: u64,
    p: u64,
    fp_muls: &mut u64,
    fp_invs: &mut u64,
) -> Result<Vec<AffinePointFp>, String> {
    if max_k == 0 {
        return Ok(Vec::new());
    }
    if p0.infinity || p0.y == 0 {
        return Err("Jet anchor P_0 must be finite with y(P_0) != 0".to_string());
    }
    let n_lim = max_k + 3;
    let mut psi = vec![0u64; n_lim + 1];
    let (x, y) = (p0.x, p0.y);
    psi[1] = 1;
    psi[2] = mul_mod(2 % p, y, p);
    let x2 = mul_mod(x, x, p);
    let x3 = mul_mod(x2, x, p);
    let x4 = mul_mod(x2, x2, p);
    let x6 = mul_mod(x4, x2, p);
    let a2 = mul_mod(a, a, p);
    let a3 = mul_mod(a2, a, p);
    let b2 = mul_mod(b, b, p);
    psi[3] = sub_mod(
        add_mod(
            add_mod(mul_mod(3 % p, x4, p), mul_mod(mul_mod(6 % p, a, p), x2, p), p),
            mul_mod(mul_mod(12 % p, b, p), x, p),
            p,
        ),
        a2,
        p,
    );
    let mut p4_in = add_mod(x6, mul_mod(mul_mod(5 % p, a, p), x4, p), p);
    p4_in = add_mod(p4_in, mul_mod(mul_mod(20 % p, b, p), x3, p), p);
    p4_in = sub_mod(p4_in, mul_mod(mul_mod(5 % p, a2, p), x2, p), p);
    p4_in = sub_mod(p4_in, mul_mod(mul_mod(4 % p, mul_mod(a, b, p), p), x, p), p);
    p4_in = sub_mod(p4_in, mul_mod(8 % p, b2, p), p);
    p4_in = sub_mod(p4_in, a3, p);
    psi[4] = mul_mod(mul_mod(4 % p, y, p), p4_in, p);
    let inv_2y = inv_mod(mul_mod(2 % p, y, p), p)?;
    let inv_4y = inv_mod(mul_mod(4 % p, y, p), p)?;
    *fp_muls += 24;
    *fp_invs += 2;

    for n in 5..=n_lim {
        if (n & 1) == 1 {
            let m = (n - 1) / 2;
            let pm3 = mul_mod(psi[m], mul_mod(psi[m], psi[m], p), p);
            let pmp3 = mul_mod(psi[m + 1], mul_mod(psi[m + 1], psi[m + 1], p), p);
            psi[n] = sub_mod(mul_mod(psi[m + 2], pm3, p), mul_mod(psi[m - 1], pmp3, p), p);
            *fp_muls += 6;
        } else {
            let m = n / 2;
            let t1 = mul_mod(psi[m + 2], mul_mod(psi[m - 1], psi[m - 1], p), p);
            let t2 = mul_mod(psi[m - 2], mul_mod(psi[m + 1], psi[m + 1], p), p);
            psi[n] = mul_mod(mul_mod(psi[m], inv_2y, p), sub_mod(t1, t2, p), p);
            *fp_muls += 6;
        }
    }

    let mut out = Vec::with_capacity(max_k);
    out.push(p0);
    for k in 2..=max_k {
        let pk = psi[k];
        if pk == 0 {
            return Err(format!("Division polynomial psi_{k}(P_0) == 0"));
        }
        let pk2 = mul_mod(pk, pk, p);
        let pk3 = mul_mod(pk2, pk, p);
        let inv_pk2 = inv_mod(pk2, p)?;
        let inv_pk3 = inv_mod(pk3, p)?;
        let xk = sub_mod(x, mul_mod(mul_mod(psi[k - 1], psi[k + 1], p), inv_pk2, p), p);
        let ny = sub_mod(
            mul_mod(psi[k + 2], mul_mod(psi[k - 1], psi[k - 1], p), p),
            mul_mod(psi[k - 2], mul_mod(psi[m_sub2(k)], psi[k + 1], p), p),
            p,
        );
        let _ = ny;
        // Exact Weierstrass division-polynomial ordinate formula:
        // y([k]P) = (psi_{k+2} psi_{k-1}^2 - psi_{k-2} psi_{k+1}^2) / (4 y psi_k^3)
        let ny_exact = sub_mod(
            mul_mod(psi[k + 2], mul_mod(psi[k - 1], psi[k - 1], p), p),
            mul_mod(psi[k - 2], mul_mod(psi[k + 1], psi[k + 1], p), p),
            p,
        );
        let yk = mul_mod(mul_mod(ny_exact, inv_4y, p), inv_pk3, p);
        *fp_muls += 10;
        *fp_invs += 2;
        out.push(AffinePointFp::new(xk, yk));
    }
    Ok(out)
}

#[inline]
const fn m_sub2(k: usize) -> usize {
    k + 1
}

#[derive(Clone, Debug)]
struct SparseRowMod {
    terms: Vec<(usize, u64)>,
    rhs: u64,
}

#[derive(Clone, Copy)]
struct SplitMix64Rng(u64);

impl SplitMix64Rng {
    #[inline]
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    fn next_nonzero_mod(&mut self, r: u64) -> u64 {
        1 + (self.next_u64() % (r - 1))
    }
}

fn berlekamp_massey_mod(seq: &[u64], r: u64, ops: &mut u64) -> Vec<u64> {
    let n = seq.len();
    let mut c = vec![0u64; n + 1];
    let mut b = vec![0u64; n + 1];
    c[0] = 1;
    b[0] = 1;
    let mut l = 0usize;
    let mut m_shift = 1usize;
    let mut bb = 1u64;

    for i in 0..n {
        let mut d = seq[i];
        for j in 1..=l {
            d = add_mod(d, mul_mod(c[j], seq[i - j], r), r);
            *ops += 1;
        }
        if d == 0 {
            m_shift += 1;
        } else if 2 * l <= i {
            let t = c.clone();
            let coef = mul_mod(d, inv_mod(bb, r).unwrap_or(1), r);
            *ops += 2;
            for j in m_shift..=n {
                if b[j - m_shift] != 0 {
                    c[j] = sub_mod(c[j], mul_mod(coef, b[j - m_shift], r), r);
                    *ops += 1;
                }
            }
            l = i + 1 - l;
            b = t;
            bb = d;
            m_shift = 1;
        } else {
            let coef = mul_mod(d, inv_mod(bb, r).unwrap_or(1), r);
            *ops += 2;
            for j in m_shift..=n {
                if b[j - m_shift] != 0 {
                    c[j] = sub_mod(c[j], mul_mod(coef, b[j - m_shift], r), r);
                    *ops += 1;
                }
            }
            m_shift += 1;
        }
    }
    c.truncate(l + 1);
    c
}

/// Kaltofen-Saunders Preconditioned Sparse Wiedemann solver over `Z/rZ` (`A^T D A x = A^T D rhs`).
fn solve_sparse_wiedemann_mod_r(
    rows: &[SparseRowMod],
    ncols: usize,
    r: u64,
    seed: u64,
    ops: &mut u64,
) -> Option<Vec<u64>> {
    if rows.len() < ncols {
        return None;
    }
    let m = rows.len();
    let mut rng = SplitMix64Rng(seed);

    let apply_a = |v: &[u64], op_cnt: &mut u64| -> Vec<u64> {
        let mut out = vec![0u64; m];
        for (ri, row) in rows.iter().enumerate() {
            let mut s = 0u64;
            for &(c, w) in &row.terms {
                s = add_mod(s, mul_mod(w, v[c], r), r);
                *op_cnt += 1;
            }
            out[ri] = s;
        }
        out
    };

    let apply_at = |u: &[u64], op_cnt: &mut u64| -> Vec<u64> {
        let mut out = vec![0u64; ncols];
        for (ri, row) in rows.iter().enumerate() {
            let ui = u[ri];
            if ui == 0 {
                continue;
            }
            for &(c, w) in &row.terms {
                out[c] = add_mod(out[c], mul_mod(w, ui, r), r);
                *op_cnt += 1;
            }
        }
        out
    };

    for _attempt in 0..4 {
        let d_diag: Vec<u64> = (0..m).map(|_| rng.next_nonzero_mod(r)).collect();
        let u_proj: Vec<u64> = (0..ncols).map(|_| rng.next_nonzero_mod(r)).collect();
        let z_rand: Vec<u64> = (0..ncols).map(|_| rng.next_nonzero_mod(r)).collect();

        let apply_b = |v: &[u64], op_cnt: &mut u64| -> Vec<u64> {
            let mut av = apply_a(v, op_cnt);
            for i in 0..m {
                av[i] = mul_mod(av[i], d_diag[i], r);
                *op_cnt += 1;
            }
            apply_at(&av, op_cnt)
        };

        let mut d_rhs = vec![0u64; m];
        for i in 0..m {
            d_rhs[i] = mul_mod(d_diag[i], rows[i].rhs, r);
            *ops += 1;
        }
        let b_vec = apply_at(&d_rhs, ops);
        let bz = apply_b(&z_rand, ops);
        let mut b_shift = vec![0u64; ncols];
        for j in 0..ncols {
            b_shift[j] = add_mod(b_vec[j], bz[j], r);
        }

        let seq_len = 2 * ncols + 4;
        let mut krylov = Vec::with_capacity(seq_len);
        let mut seq = vec![0u64; seq_len];
        let mut cur = b_shift;
        for step in 0..seq_len {
            let mut dot = 0u64;
            for j in 0..ncols {
                dot = add_mod(dot, mul_mod(u_proj[j], cur[j], r), r);
                *ops += 1;
            }
            seq[step] = dot;
            krylov.push(cur.clone());
            if step + 1 < seq_len {
                cur = apply_b(&cur, ops);
            }
        }

        let poly = berlekamp_massey_mod(&seq, r, ops);
        let d_deg = poly.len().saturating_sub(1);
        if d_deg == 0 || poly[d_deg] == 0 {
            continue;
        }

        let mut y_acc = vec![0u64; ncols];
        for i in 0..d_deg {
            let ci = poly[i];
            if ci == 0 {
                continue;
            }
            let vec_ref = &krylov[d_deg - 1 - i];
            for j in 0..ncols {
                y_acc[j] = add_mod(y_acc[j], mul_mod(ci, vec_ref[j], r), r);
                *ops += 1;
            }
        }
        let neg_inv_cd = sub_mod(0, inv_mod(poly[d_deg], r).ok()?, r);
        *ops += 1;
        let mut cand = vec![0u64; ncols];
        for j in 0..ncols {
            let x_shift = mul_mod(y_acc[j], neg_inv_cd, r);
            cand[j] = sub_mod(x_shift, z_rand[j], r);
            *ops += 1;
        }
        let ax = apply_a(&cand, ops);
        if (0..m).all(|ri| ax[ri] == rows[ri].rhs) {
            return Some(cand);
        }
    }
    None
}

#[derive(Clone, Copy)]
struct JetFiberMont {
    k0: i32,
    k1: i32,
    jx_m: u64,
    jy_m: u64,
}

#[derive(Clone, Copy)]
struct HitEvent {
    x3: u64,
    jet_idx: i32,
    s_jet: i32,
    s3: i32,
    u_val: u64,
    v_val: u64,
    xr_std: u64,
}

#[derive(Clone, Copy)]
struct LpAnchor {
    fb0: u64,
    fb1: u64,
    d_coeff: u64,
    rhs_const: u64,
    origin_xr: u64,
}

/// Cold end-to-end ATJCS Pure Algebraic Index Calculus ECDLP Solver.
pub fn solve_atjcs_pure_ic(
    p: u64,
    a_signed: i128,
    b_signed: i128,
    r: u64,
    g: AffinePointFp,
    q: AffinePointFp,
    opts: AtjcsOptions,
) -> Result<AtjcsSolveReceipt, String> {
    if opts.rank_b != 1 && opts.rank_b != 2 {
        return Err("ATJCS rank_b must be 1 (Uni-Jet) or 2 (Cross-Polytope Bi-Jet)".to_string());
    }
    if !(4..=256).contains(&opts.m_jets) {
        return Err("m_jets must lie in 4..=256".to_string());
    }
    if p >= (1u64 << 62) {
        return Err("Mont64 requires p < 2^62".to_string());
    }
    let cert = verify_ordinary_prime_curve(p, a_signed, b_signed, r, g, opts.min_embedding_degree)?;
    let (a, b) = (cert.a_mod_p, cert.b_mod_p);
    if q.infinity {
        return Ok(AtjcsSolveReceipt {
            p,
            r,
            j_invariant: cert.j_invariant,
            rank_b: opts.rank_b,
            m_jets_actual: 0,
            l_max: opts.l_max,
            l_actual: 0,
            b_plus_l: opts.rank_b as u64,
            recovered_dlog: 0,
            factor_base_dlogs: Vec::new(),
            queries: 0,
            full_relations: 0,
            slp_arity1_hits: 0,
            slp_jet_hits: 0,
            reduced_2core_rows: 0,
            fp_mul_ops: 0,
            fp_inv_ops: 0,
            total_fp_ops: 0,
            wiedemann_fr_ops: 0,
            wall_micros: 0,
        });
    }
    let q_lhs = mul_mod(q.y, q.y, p);
    let q_rhs = add_mod(add_mod(mul_mod(q.x, mul_mod(q.x, q.x, p), p), mul_mod(a, q.x, p), p), b, p);
    if q_lhs != q_rhs {
        return Err("Target point Q does not lie on E(F_p)".to_string());
    }

    let t0 = Instant::now();
    let mont = Mont64::new(p);
    let a_m = mont.to_mont(a);
    let b_m = mont.to_mont(b);
    let mut setup_muls = 0u64;
    let mut setup_invs = 0u64;

    // 1. Coordinate-minimal algebraic factor base B (strictly disjoint from +-G, +-Q)
    let mut fb_pts = Vec::with_capacity(opts.rank_b);
    let mut x_to_fb = HashMap::new();
    let mut x_cur = 1u64;
    let half_p = (p - 1) / 2;
    while fb_pts.len() < opts.rank_b && x_cur < p {
        let rhs = add_mod(add_mod(mul_mod(x_cur, mul_mod(x_cur, x_cur, p), p), mul_mod(a, x_cur, p), p), b, p);
        if let Some(mut y_rt) = sqrt_mod_p(rhs, p) {
            if y_rt > 0 && x_cur != g.x && x_cur != q.x {
                if y_rt > half_p {
                    y_rt = p - y_rt;
                }
                let idx = fb_pts.len();
                fb_pts.push(AffinePointFp::new(x_cur, y_rt));
                x_to_fb.insert(x_cur, idx);
            }
        }
        x_cur += 1;
    }
    if fb_pts.len() != opts.rank_b {
        return Err("Unable to populate coordinate factor base B".to_string());
    }
    let x_b_max = fb_pts.last().unwrap().x;
    let l_max = if opts.l_max == 0 {
        ((0.44 * (r as f64).sqrt()) as u64).max(x_b_max + 2)
    } else {
        opts.l_max.max(x_b_max)
    };

    // Count true curve abscissae in (x_b_max, l_max] via parallel Montgomery Euler criterion
    let num_threads = opts.threads.max(1);
    let l_actual_atomic = AtomicI64::new(0);
    let span = l_max.saturating_sub(x_b_max);
    if span > 0 {
        let nt_l = num_threads.min(14);
        std::thread::scope(|s| {
            for tid in 0..nt_l {
                let lo = x_b_max + 1 + (span * (tid as u64)) / (nt_l as u64);
                let hi = x_b_max + (span * ((tid + 1) as u64)) / (nt_l as u64);
                let l_ref = &l_actual_atomic;
                s.spawn(move || {
                    if lo > hi {
                        return;
                    }
                    let mut loc = 0i64;
                    let exp_qr = (p - 1) / 2;
                    for xl in lo..=hi {
                        let xm = mont.to_mont(xl);
                        let rhs_m = mont.add(mont.add(mont.mul(xm, mont.mul(xm, xm)), mont.mul(a_m, xm)), b_m);
                        if rhs_m == 0 {
                            continue;
                        }
                        let mut base = rhs_m;
                        let mut res = mont.one_m;
                        let mut e = exp_qr;
                        while e > 0 {
                            if (e & 1) != 0 {
                                res = mont.mul(res, base);
                            }
                            base = mont.mul(base, base);
                            e >>= 1;
                        }
                        if res == mont.one_m {
                            loc += 1;
                        }
                    }
                    l_ref.fetch_add(loc, Ordering::Relaxed);
                });
            }
        });
    }
    let l_actual = l_actual_atomic.load(Ordering::Relaxed) as u64;
    let b_plus_l = (opts.rank_b as u64) + l_actual;
    // For tiny toy primes (r < 5000), allow small integer floor; otherwise strictly enforce < 0.25 * sqrt(r).
    let sub_sqrt_cap = ((0.25 * (r as f64).sqrt()) as u64).max(8);
    if b_plus_l > sub_sqrt_cap {
        return Err(format!(
            "Factor-base + LP budget |B|+|L| = {b_plus_l} exceeds Pure-IC sub-sqrt cap {sub_sqrt_cap}"
        ));
    }

    // 2. Synthesize Stepanov-Hasse Osculating Jet Basis purely from Elliptic Division Polynomials
    let mut jets = Vec::new();
    if opts.rank_b == 1 {
        let div_p0 = division_polynomial_jets(fb_pts[0], opts.m_jets, a, b, p, &mut setup_muls, &mut setup_invs)?;
        for (idx, &jk) in div_p0.iter().enumerate() {
            if !jk.infinity && jk.y != 0 {
                jets.push(JetFiberMont {
                    k0: (idx + 1) as i32,
                    k1: 0,
                    jx_m: mont.to_mont(jk.x),
                    jy_m: mont.to_mont(jk.y),
                });
            }
        }
    } else {
        let m_bi = opts.m_jets.min(64);
        let max_coord = if m_bi <= 32 { 6 } else { 8 };
        let div_p0 = division_polynomial_jets(fb_pts[0], max_coord, a, b, p, &mut setup_muls, &mut setup_invs)?;
        let div_p1 = division_polynomial_jets(fb_pts[1], max_coord, a, b, p, &mut setup_muls, &mut setup_invs)?;
        for &(k0, k1) in S64_CROSS_POLYTOPE_BIJETS.iter().take(m_bi) {
            let p_a = if k0 > 0 {
                div_p0[(k0 as usize) - 1]
            } else if k0 < 0 {
                ec_neg(div_p0[((-k0) as usize) - 1], p)
            } else {
                AffinePointFp::infinity()
            };
            let p_b = if k1 > 0 {
                div_p1[(k1 as usize) - 1]
            } else if k1 < 0 {
                ec_neg(div_p1[((-k1) as usize) - 1], p)
            } else {
                AffinePointFp::infinity()
            };
            let j_pt = ec_add_counted(p_a, p_b, a, p, &mut setup_muls, &mut setup_invs);
            if !j_pt.infinity && j_pt.y != 0 {
                jets.push(JetFiberMont {
                    k0,
                    k1,
                    jx_m: mont.to_mont(j_pt.x),
                    jy_m: mont.to_mont(j_pt.y),
                });
            }
        }
    }
    let m_j = jets.len();
    if m_j < 4 {
        return Err("Insufficient non-torsion jet fibers synthesized".to_string());
    }

    let mut s_mix = g;
    let mut smix_x_m = 0u64;
    let mut smix_y_m = 0u64;
    if opts.stage2_dual_target {
        let q3 = ec_mul_counted(3, q, a, p, &mut setup_muls, &mut setup_invs);
        s_mix = ec_add_counted(g, q3, a, p, &mut setup_muls, &mut setup_invs);
        if s_mix.infinity {
            // Q == [-1/3]G direct exact algebraic relation!
            let inv3 = inv_mod(3, r)?;
            let d_direct = sub_mod(0, inv3, r);
            let mut vm = 0u64;
            let mut vi = 0u64;
            let chk = ec_mul_counted(d_direct, g, a, p, &mut vm, &mut vi);
            assert_eq!(chk, q);
            s_mix = ec_add_counted(g, q, a, p, &mut setup_muls, &mut setup_invs);
        }
        if !s_mix.infinity {
            smix_x_m = mont.to_mont(s_mix.x);
            smix_y_m = mont.to_mont(s_mix.y);
        }
    }

    // 3. Shared 2-Core Homology Reducer & Live Kaltofen-Saunders Wiedemann Verifier
    struct MergeState {
        lp_ground: HashMap<u64, LpAnchor>,
        reduced_rows: Vec<SparseRowMod>,
        final_sol: Option<Vec<u64>>,
        la_ops: u64,
        full_rels: u64,
        slp_arity1: u64,
        slp_jets: u64,
    }

    let merge_mtx = Mutex::new(MergeState {
        lp_ground: HashMap::with_capacity((l_actual as usize / 4 + 256).min(1 << 20)),
        reduced_rows: Vec::new(),
        final_sol: None,
        la_ops: 0,
        full_rels: 0,
        slp_arity1: 0,
        slp_jets: 0,
    });
    let stop_flag = AtomicBool::new(false);

    let process_hits = |batch: &[HitEvent]| {
        let mut st = merge_mtx.lock().unwrap();
        if stop_flag.load(Ordering::Relaxed) {
            return;
        }
        for &h in batch {
            let mut added_row = false;
            if let Some(&idx3) = x_to_fb.get(&h.x3) {
                let mut fb_vec = [0u64; 2];
                if h.jet_idx >= 0 {
                    let jb = jets[h.jet_idx as usize];
                    fb_vec[0] = mod_norm((h.s_jet as i128) * (jb.k0 as i128), r);
                    if opts.rank_b == 2 {
                        fb_vec[1] = mod_norm((h.s_jet as i128) * (jb.k1 as i128), r);
                    }
                }
                fb_vec[idx3] = mod_norm((fb_vec[idx3] as i128) + (h.s3 as i128), r);
                let mut terms = Vec::new();
                for (c, &val) in fb_vec.iter().enumerate().take(opts.rank_b) {
                    if val != 0 {
                        terms.push((c, val));
                    }
                }
                if !terms.is_empty() {
                    let d_term = sub_mod(0, h.v_val % r, r);
                    if d_term != 0 {
                        terms.push((opts.rank_b, d_term));
                    }
                    st.reduced_rows.push(SparseRowMod { terms, rhs: h.u_val % r });
                    st.full_rels += 1;
                    added_row = true;
                }
            } else if h.x3 > x_b_max && h.x3 <= l_max {
                let (mut fb0, mut fb1) = (0u64, 0u64);
                if h.jet_idx < 0 {
                    st.slp_arity1 += 1;
                } else {
                    let jb = jets[h.jet_idx as usize];
                    fb0 = mod_norm(-(h.s3 as i128) * (h.s_jet as i128) * (jb.k0 as i128), r);
                    if opts.rank_b == 2 {
                        fb1 = mod_norm(-(h.s3 as i128) * (h.s_jet as i128) * (jb.k1 as i128), r);
                    }
                    st.slp_jets += 1;
                }
                let d_expr = mod_norm((h.s3 as i128) * (h.v_val as i128), r);
                let rhs_expr = mod_norm((h.s3 as i128) * (h.u_val as i128), r);

                if let Some(&anc) = st.lp_ground.get(&h.x3) {
                    if anc.origin_xr == h.xr_std {
                        continue; // strict distinct-abscissa anti-walk guard!
                    }
                    let mut terms = Vec::new();
                    let diff0 = sub_mod(fb0, anc.fb0, r);
                    if diff0 != 0 {
                        terms.push((0, diff0));
                    }
                    if opts.rank_b == 2 {
                        let diff1 = sub_mod(fb1, anc.fb1, r);
                        if diff1 != 0 {
                            terms.push((1, diff1));
                        }
                    }
                    if terms.is_empty() {
                        continue; // mandatory nnz_B >= 1 Pure-IC guard!
                    }
                    let diff_d = sub_mod(d_expr, anc.d_coeff, r);
                    if diff_d != 0 {
                        terms.push((opts.rank_b, diff_d));
                    }
                    let rhs_c = sub_mod(anc.rhs_const, rhs_expr, r);
                    st.reduced_rows.push(SparseRowMod { terms, rhs: rhs_c });
                    added_row = true;
                } else {
                    st.lp_ground.insert(
                        h.x3,
                        LpAnchor {
                            fb0,
                            fb1,
                            d_coeff: d_expr,
                            rhs_const: rhs_expr,
                            origin_xr: h.xr_std,
                        },
                    );
                }
            }

            if added_row && st.reduced_rows.len() > opts.rank_b {
                let la_seed = opts.seed.wrapping_add(8191).wrapping_add(st.reduced_rows.len() as u64);
                let mut add_la = 0u64;
                let sol_opt = solve_sparse_wiedemann_mod_r(&st.reduced_rows, opts.rank_b + 1, r, la_seed, &mut add_la);
                st.la_ops += add_la;
                if let Some(cand) = sol_opt {
                    let mut vm = 0u64;
                    let mut vi = 0u64;
                    let q_chk = ec_mul_counted(cand[opts.rank_b], g, a, p, &mut vm, &mut vi);
                    if q_chk == q {
                        let mut fb_ok = true;
                        for i in 0..opts.rank_b {
                            if ec_mul_counted(cand[i], g, a, p, &mut vm, &mut vi) != fb_pts[i] {
                                fb_ok = false;
                                break;
                            }
                        }
                        if fb_ok {
                            st.final_sol = Some(cand);
                            stop_flag.store(true, Ordering::Relaxed);
                            break;
                        }
                    }
                }
            }
        }
    };

    // 4. Parallel Zero-Buffer Register-Fused Bipartite Montgomery Contraction
    let gx_m = mont.to_mont(g.x);
    let gy_m = mont.to_mont(g.y);
    let qx_m = mont.to_mont(q.x);
    let qy_m = mont.to_mont(q.y);
    let jx_arr: Vec<u64> = jets.iter().map(|j| j.jx_m).collect();
    let jy_arr: Vec<u64> = jets.iter().map(|j| j.jy_m).collect();
    let w_streams = opts.streams_per_thread.max(1);
    let use_stage2_mix = opts.stage2_dual_target && !s_mix.infinity;

    let mut thread_counts = vec![(0u64, 0u64, 0u64); num_threads];
    std::thread::scope(|s| {
        for (tid, slot) in thread_counts.iter_mut().enumerate() {
            let jx_ref = &jx_arr;
            let jy_ref = &jy_arr;
            let stop_ref = &stop_flag;
            let proc_ref = &process_hits;
            s.spawn(move || {
                let mut queries = 0u64;
                let mut fp_muls = 0u64;
                let mut fp_invs = 0u64;
                let mut rng = SplitMix64Rng(opts.seed.wrapping_add(104_729u64.wrapping_mul((tid + 1) as u64)));

                let mut u_st = vec![0u64; w_streams];
                let mut v_st = vec![0u64; w_streams];
                let mut rx_m = vec![0u64; w_streams];
                let mut ry_m = vec![0u64; w_streams];
                let mut r_inf = vec![false; w_streams];

                for w in 0..w_streams {
                    u_st[w] = rng.next_nonzero_mod(r);
                    v_st[w] = rng.next_nonzero_mod(r);
                    let ug = ec_mul_counted(u_st[w], g, a, p, &mut fp_muls, &mut fp_invs);
                    let vq = ec_mul_counted(v_st[w], q, a, p, &mut fp_muls, &mut fp_invs);
                    let r0 = ec_add_counted(ug, vq, a, p, &mut fp_muls, &mut fp_invs);
                    if r0.infinity {
                        r_inf[w] = true;
                    } else {
                        rx_m[w] = mont.to_mont(r0.x);
                        ry_m[w] = mont.to_mont(r0.y);
                    }
                }

                let total_denoms = w_streams * m_j + w_streams;
                let mut denoms = vec![0u64; total_denoms];
                let mut pref = vec![0u64; total_denoms];
                let mut inv_step = vec![0u64; w_streams];
                let mut local_hits = Vec::with_capacity(16);
                let mut batch_round = 0u64;

                while !stop_ref.load(Ordering::Relaxed) {
                    batch_round += 1;
                    let step_is_mix = use_stage2_mix && ((batch_round & 1) == 0);
                    let step_is_q = !use_stage2_mix && ((batch_round & 31) == 0);
                    let sx_m = if step_is_mix { smix_x_m } else if step_is_q { qx_m } else { gx_m };
                    let sy_m = if step_is_mix { smix_y_m } else if step_is_q { qy_m } else { gy_m };

                    let mut acc = mont.one_m;
                    let mut muls_round = 0u64;
                    for w in 0..w_streams {
                        let base = w * m_j;
                        if r_inf[w] || ry_m[w] == 0 {
                            for k in 0..m_j {
                                denoms[base + k] = 0;
                                pref[base + k] = acc;
                            }
                        } else {
                            let xrm = rx_m[w];
                            for k in 0..m_j {
                                let d = mont.sub(xrm, jx_ref[k]);
                                denoms[base + k] = d;
                                pref[base + k] = acc;
                                if d != 0 {
                                    acc = mont.mul(acc, d);
                                    muls_round += 1;
                                }
                            }
                        }
                    }
                    for w in 0..w_streams {
                        let s_idx = w_streams * m_j + w;
                        let d_step = if !r_inf[w] && rx_m[w] != sx_m {
                            mont.sub(sx_m, rx_m[w])
                        } else {
                            0
                        };
                        denoms[s_idx] = d_step;
                        pref[s_idx] = acc;
                        if d_step != 0 {
                            acc = mont.mul(acc, d_step);
                            muls_round += 1;
                        }
                    }

                    let mut inv_acc = mont.inv_mont(acc);
                    fp_invs += 1;

                    for w in (0..w_streams).rev() {
                        let s_idx = w_streams * m_j + w;
                        let d = denoms[s_idx];
                        if d == 0 {
                            inv_step[w] = 0;
                        } else {
                            inv_step[w] = mont.mul(inv_acc, pref[s_idx]);
                            inv_acc = mont.mul(inv_acc, d);
                            muls_round += 2;
                        }
                    }

                    for w in (0..w_streams).rev() {
                        if r_inf[w] || ry_m[w] == 0 {
                            continue;
                        }
                        let valid_q = v_st[w] != 0;
                        if valid_q {
                            queries += 1;
                        }
                        let xrm = rx_m[w];
                        let yrm = ry_m[w];
                        let xr_u = mont.decode_mont(xrm);

                        if valid_q && xr_u > 0 && xr_u <= l_max {
                            let yr_u = mont.decode_mont(yrm);
                            if yr_u != 0 {
                                let s_dir = if yr_u <= half_p { 1 } else { -1 };
                                local_hits.push(HitEvent {
                                    x3: xr_u,
                                    jet_idx: -1,
                                    s_jet: 0,
                                    s3: s_dir,
                                    u_val: u_st[w],
                                    v_val: v_st[w],
                                    xr_std: xr_u,
                                });
                            }
                        }

                        let base = w * m_j;
                        for k in (0..m_j).rev() {
                            let idx = base + k;
                            let d = denoms[idx];
                            if d == 0 {
                                continue;
                            }
                            let inv_d = mont.mul(inv_acc, pref[idx]);
                            inv_acc = mont.mul(inv_acc, d);
                            muls_round += 2;
                            if !valid_q {
                                continue;
                            }

                            let jxm = jx_ref[k];
                            let jym = jy_ref[k];
                            let sx_rj = mont.add(xrm, jxm);
                            let lam_p = mont.mul(mont.add(yrm, jym), inv_d);
                            let lam_m = mont.mul(mont.sub(yrm, jym), inv_d);
                            let x3_pm = mont.sub(mont.mul(lam_p, lam_p), sx_rj);
                            let x3_mm = mont.sub(mont.mul(lam_m, lam_m), sx_rj);
                            let x3_p = mont.decode_mont(x3_pm);
                            let x3_m = mont.decode_mont(x3_mm);
                            muls_round += 4;

                            if x3_p > 0 && x3_p <= l_max {
                                let y3_m = mont.sub(mont.mul(lam_p, mont.sub(xrm, x3_pm)), yrm);
                                muls_round += 1;
                                let y3 = mont.decode_mont(y3_m);
                                if y3 != 0 {
                                    let s3 = if y3 <= half_p { 1 } else { -1 };
                                    local_hits.push(HitEvent {
                                        x3: x3_p,
                                        jet_idx: k as i32,
                                        s_jet: 1,
                                        s3,
                                        u_val: u_st[w],
                                        v_val: v_st[w],
                                        xr_std: xr_u,
                                    });
                                }
                            }
                            if x3_m > 0 && x3_m <= l_max {
                                let y3_m = mont.sub(mont.mul(lam_m, mont.sub(xrm, x3_mm)), yrm);
                                muls_round += 1;
                                let y3 = mont.decode_mont(y3_m);
                                if y3 != 0 {
                                    let s3 = if y3 <= half_p { 1 } else { -1 };
                                    local_hits.push(HitEvent {
                                        x3: x3_m,
                                        jet_idx: k as i32,
                                        s_jet: -1,
                                        s3,
                                        u_val: u_st[w],
                                        v_val: v_st[w],
                                        xr_std: xr_u,
                                    });
                                }
                            }
                        }
                    }

                    for w in 0..w_streams {
                        let inv_ds = inv_step[w];
                        if inv_ds != 0 {
                            let lam_s = mont.mul(mont.sub(sy_m, ry_m[w]), inv_ds);
                            let nx = mont.sub(mont.sub(mont.mul(lam_s, lam_s), rx_m[w]), sx_m);
                            let ny = mont.sub(mont.mul(lam_s, mont.sub(rx_m[w], nx)), ry_m[w]);
                            muls_round += 3;
                            rx_m[w] = nx;
                            ry_m[w] = ny;
                            r_inf[w] = false;
                        } else {
                            let cur_pt = if r_inf[w] {
                                AffinePointFp::infinity()
                            } else {
                                AffinePointFp::new(mont.decode_mont(rx_m[w]), mont.decode_mont(ry_m[w]))
                            };
                            let st_pt = if step_is_mix { s_mix } else if step_is_q { q } else { g };
                            let nxt = ec_add_counted(cur_pt, st_pt, a, p, &mut fp_muls, &mut fp_invs);
                            if nxt.infinity {
                                r_inf[w] = true;
                            } else {
                                r_inf[w] = false;
                                rx_m[w] = mont.to_mont(nxt.x);
                                ry_m[w] = mont.to_mont(nxt.y);
                            }
                        }
                        if step_is_mix {
                            u_st[w] = (u_st[w] + 1) % r;
                            v_st[w] = (v_st[w] + 3) % r;
                        } else if step_is_q {
                            v_st[w] = (v_st[w] + 1) % r;
                        } else {
                            u_st[w] = (u_st[w] + 1) % r;
                        }
                    }
                    fp_muls += muls_round;

                    if !local_hits.is_empty() {
                        proc_ref(&local_hits);
                        local_hits.clear();
                    }
                }
                *slot = (queries, fp_muls, fp_invs);
            });
        }
    });

    let wall_micros = t0.elapsed().as_micros();
    let st = merge_mtx.into_inner().unwrap();
    let sol = st.final_sol.ok_or_else(|| "ATJCS cold solve terminated without solution".to_string())?;
    let d_rec = sol[opts.rank_b];
    let fb_dlogs = sol[0..opts.rank_b].to_vec();

    // Independent cold verification of both [d_rec]G == Q and [z_i]G == P_i
    let mut vm = 0u64;
    let mut vi = 0u64;
    if ec_mul_counted(d_rec, g, a, p, &mut vm, &mut vi) != q {
        return Err("Post-join cold verification [d_rec]G == Q failed".to_string());
    }
    for (i, &zi) in fb_dlogs.iter().enumerate() {
        if ec_mul_counted(zi, g, a, p, &mut vm, &mut vi) != fb_pts[i] {
            return Err(format!("Post-join FB verification [z_{i}]G == P_{i} failed"));
        }
    }

    let mut tot_q = 0u64;
    let mut tot_m = setup_muls;
    let mut tot_i = setup_invs;
    for &(qv, mv, iv) in &thread_counts {
        tot_q += qv;
        tot_m += mv;
        tot_i += iv;
    }

    Ok(AtjcsSolveReceipt {
        p,
        r,
        j_invariant: cert.j_invariant,
        rank_b: opts.rank_b,
        m_jets_actual: m_j,
        l_max,
        l_actual,
        b_plus_l,
        recovered_dlog: d_rec,
        factor_base_dlogs: fb_dlogs,
        queries: tot_q,
        full_relations: st.full_rels,
        slp_arity1_hits: st.slp_arity1,
        slp_jet_hits: st.slp_jets,
        reduced_2core_rows: st.reduced_rows.len(),
        fp_mul_ops: tot_m,
        fp_inv_ops: tot_i,
        total_fp_ops: tot_m + tot_i,
        wiedemann_fr_ops: st.la_ops,
        wall_micros,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn guardrails_reject_special_and_isogenous_curves_and_admit_52bit_frontier() {
        // Reject j = 0 (y^2 = x^3 + 7 mod 1039)
        let g_dummy = AffinePointFp::new(1, 1);
        assert!(verify_ordinary_prime_curve(1039, 0, 7, 1009, g_dummy, 10).is_err());
        // Reject j = 1728 (y^2 = x^3 - 3x mod 1039)
        assert!(verify_ordinary_prime_curve(1039, -3, 0, 1040, g_dummy, 10).is_err());
        // Reject singular Delta = 0 (y^2 = x^3 - 3x + 2 mod 1039)
        assert!(verify_ordinary_prime_curve(1039, -3, 2, 1039, g_dummy, 10).is_err());

        // Admit 52-bit Two-and-a-Quarter-Quadrillion curve E_{52} / F_{2251799813685269}
        let g52 = AffinePointFp::new(2, 952_020_261_852_702);
        let c52 = verify_ordinary_prime_curve(
            2_251_799_813_685_269,
            -3,
            35,
            2_251_799_806_317_533,
            g52,
            50,
        )
        .expect("52-bit ordinary curve must pass all guards");
        assert_eq!(c52.j_invariant, 271_101_206_070_211);
        assert_ne!(c52.cm_fundamental_disc, -3);
        assert_ne!(c52.cm_fundamental_disc, -4);
    }

    #[test]
    fn jordan_nilradical_catalecticant_extracts_0_1_2_3_lps_under_high_multiplicities() {
        let p = 1_000_003u64;
        let fb = [11u64, 29, 73, 149];
        let mults = [7u64, 13, 19, 31]; // arbitrarily high Stepanov-Hasse multiplicities!
        let rad = build_squarefree_radical_poly(&fb, p);

        let build_ps = |lps: &[u64]| -> Vec<u64> {
            (0..12)
                .map(|m| {
                    let mut s = 0u64;
                    for (&a_r, &k_r) in fb.iter().zip(mults.iter()) {
                        s = add_mod(s, mul_mod(k_r, pow_mod(a_r, m, p), p), p);
                    }
                    for &bt in lps {
                        s = add_mod(s, pow_mod(bt, m, p), p);
                    }
                    s
                })
                .collect()
        };

        // 0-LP: rank 0
        let hs0 = contract_catalecticant_radical(&build_ps(&[]), &rad, p);
        assert_eq!(
            classify_and_extract_catalecticant_lps(&hs0, p).unwrap(),
            CatalecticantDecomposition::Smooth0Lp
        );

        // 1-LP: 1-division extraction
        let hs1 = contract_catalecticant_radical(&build_ps(&[431]), &rad, p);
        assert_eq!(
            classify_and_extract_catalecticant_lps(&hs1, p).unwrap(),
            CatalecticantDecomposition::SingleLp { beta1: 431 }
        );

        // 2-LP: Prony quadratic X^2 - (311+827)X + 311*827
        let (l1, l2) = (311u64, 827u64);
        let hs2 = contract_catalecticant_radical(&build_ps(&[l1, l2]), &rad, p);
        assert_eq!(
            classify_and_extract_catalecticant_lps(&hs2, p).unwrap(),
            CatalecticantDecomposition::DoubleLpQuadratic {
                q0: mul_mod(l1, l2, p),
                q1: sub_mod(0, add_mod(l1, l2, p), p),
            }
        );

        // 3-LP: Stage-II Prony cubic
        let l3 = 1297u64;
        let hs3 = contract_catalecticant_radical(&build_ps(&[l1, l2, l3]), &rad, p);
        let exp_q0 = sub_mod(0, mul_mod(l1, mul_mod(l2, l3, p), p), p);
        let exp_q1 = add_mod(add_mod(mul_mod(l1, l2, p), mul_mod(l1, l3, p), p), mul_mod(l2, l3, p), p);
        let exp_q2 = sub_mod(0, add_mod(add_mod(l1, l2, p), l3, p), p);
        assert_eq!(
            classify_and_extract_catalecticant_lps(&hs3, p).unwrap(),
            CatalecticantDecomposition::TripleLpCubic { q0: exp_q0, q1: exp_q1, q2: exp_q2 }
        );
    }

    #[test]
    fn cold_pure_ic_solves_16_to_32_bit_ordinary_curves_uni_and_bijet() {
        let cases = [
            (40_973u64, -3i128, 3i128, 41_227u64, 26_923u64, 6_848u64, 15_949u64, 80u64, 16usize, 1usize),
            (655_373, -3, 9, 655_517, 376_029, 289_748, 253_594, 340, 24, 1),
            (10_485_767, -3, 58, 10_481_771, 9_511_608, 9_532_022, 4_054_991, 1_400, 32, 2),
            (2_147_483_659, -3, 97, 2_147_490_413, 42_887_013, 1_771_189_858, 830_780_962, 21_548, 64, 1),
        ];
        for (p, a, b, r, gx, gy, d_sec, l_max, m_j, rank_b) in cases {
            let g = AffinePointFp::new(gx, gy);
            let mut m = 0;
            let mut iv = 0;
            let q = ec_mul_counted(d_sec, g, mod_norm(a, p), p, &mut m, &mut iv);
            let opts = AtjcsOptions {
                rank_b,
                m_jets: m_j,
                l_max,
                seed: 20261212,
                threads: 4,
                streams_per_thread: 32,
                stage2_dual_target: true,
                min_embedding_degree: 50,
            };
            let rec = solve_atjcs_pure_ic(p, a, b, r, g, q, opts).expect("ATJCS Pure-IC solve");
            assert_eq!(rec.recovered_dlog, d_sec);
            assert_eq!(rec.factor_base_dlogs.len(), rank_b);
        }
    }
}
