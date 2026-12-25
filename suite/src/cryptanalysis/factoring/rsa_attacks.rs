//! **Classic attacks on weak RSA keys** — each exploits a structural
//! mistake rather than the size of `n`.
//!
//! | attack | weakness | cost |
//! |---|---|---|
//! | [`fermat`] | `|p − q|` small | `O((p − q)² / √n)` steps (1 step if `|p − q| < n^{1/4}`) |
//! | [`wiener`] | `d < n^{1/4} / 3` | `O(log n)` continued-fraction convergents |
//! | [`hastad_broadcast`] | same `m`, small `e`, `e` moduli | one CRT + one integer root |
//! | [`common_modulus`] | same `m` and `n`, coprime `e₁, e₂` | one extended gcd |
//! | [`small_e_root`] | `mᵉ < n` (or `mᵉ < k·n` for tiny `k`), no padding | integer roots |
//! | [`batch_gcd`] | moduli sharing a prime (bad RNG) | product + remainder trees, quasi-linear |
//! | [`factor_from_private_exponent`] | a leaked `d` | expected ≤ 2 random bases |
//! | [`coppersmith_partial_p`] | high bits of `p` known (Howgrave-Graham lattice) | LLL on a `2m+1`-dimensional lattice; reach `≈ n^{1/4}` unknown part |
//!
//! **Wiener (1990).**  `e·d − k·φ(n) = 1` with `φ(n) ≈ n` means `k/d` is an
//! unusually good rational approximation of `e/n`; when
//! `d < n^{1/4}/3` (and `q < p < 2q`) Legendre's theorem makes `k/d` a
//! convergent of the continued fraction of `e/n`.  Each convergent gives a
//! candidate `φ = (e·d − 1)/k`, and `p, q` are the roots of
//! `x² − (n − φ + 1)x + n`.  Boneh–Durfee (`d < n^{0.292}`, a lattice
//! attack) is not implemented.
//!
//! **Håstad (1985), broadcast.**  `cᵢ = mᵉ mod nᵢ` for `i = 1..e`; the CRT
//! gives `mᵉ mod ∏ nᵢ`, and `mᵉ < ∏ nᵢ` so it is `mᵉ` over the integers.
//! (Non-coprime moduli are a bonus: their gcd factors both.)
//!
//! **Batch GCD (Bernstein 2004; Heninger et al., "Mining your Ps and Qs",
//! USENIX Security 2012).**  With `P = ∏ nᵢ` from a product tree,
//! `gᵢ = gcd(nᵢ, (P mod nᵢ²)/nᵢ)` is the product of the primes `nᵢ`
//! shares with the others; the remainders come down a remainder tree.
//!
//! **(n, e, d) → p, q** (folklore; e.g. Boneh, "Twenty years of attacks on
//! the RSA cryptosystem", 1999).  `k = e·d − 1` is a multiple of
//! `λ(n)`; write `k = 2ᵗ r`, pick random `g`: the sequence
//! `g^r, g^{2r}, …` reaches 1, and the element before that is a
//! non-trivial square root of 1 with probability ≥ 1/2, giving
//! `gcd(x − 1, n) ∈ {p, q}`.
//!
//! Every result is verified: factors by multiplication, recovered
//! plaintexts by re-encryption, recovered exponents by `e·d ≡ 1 (mod λ)`
//! and a test encryption.

use num_bigint::{BigInt, BigUint, RandBigInt};
use num_integer::Integer;
use num_traits::{One, Signed, ToPrimitive, Zero};
use rand::{rngs::SmallRng, SeedableRng};
use serde::Serialize;
use std::time::Instant;

use super::arith::{exact_root, ext_gcd, isqrt_exact, secs};
use super::serde_big;
use crate::cryptanalysis::lattice::{lll_compress, lll_reduce, lll_reduce_hp};
use crate::utils::mod_inverse;

/// Two verified prime-candidate factors `p ≤ q` of `n`, if `p·q = n`.
fn verified_pair(n: &BigUint, p: BigUint) -> Option<(BigUint, BigUint)> {
    if p.is_zero() || p.is_one() || &p >= n {
        return None;
    }
    let (q, r) = n.div_rem(&p);
    if r.is_zero() && &p * &q == *n {
        Some(if p <= q { (p, q) } else { (q, p) })
    } else {
        None
    }
}

/// Outcome of an attack that factors `n`.
#[derive(Clone, Debug, Serialize)]
pub struct FactorAttackResult {
    /// Attack name.
    pub attack: &'static str,
    /// The modulus.
    #[serde(with = "serde_big::biguint")]
    pub n: BigUint,
    /// Smaller factor.
    #[serde(with = "serde_big::opt_biguint")]
    pub p: Option<BigUint>,
    /// Larger factor.
    #[serde(with = "serde_big::opt_biguint")]
    pub q: Option<BigUint>,
    /// Recovered private exponent (Wiener).
    #[serde(with = "serde_big::opt_biguint")]
    pub d: Option<BigUint>,
    /// `p·q = n` (and, for Wiener, `e·d ≡ 1`) was checked.
    pub verified: bool,
    /// Iterations / convergents / bases tried.
    pub iterations: u64,
    /// Wall-clock seconds.
    pub seconds: f64,
}

impl FactorAttackResult {
    fn new(attack: &'static str, n: &BigUint) -> Self {
        FactorAttackResult {
            attack,
            n: n.clone(),
            p: None,
            q: None,
            d: None,
            verified: false,
            iterations: 0,
            seconds: 0.0,
        }
    }

    fn set_factor(&mut self, f: BigUint) -> bool {
        match verified_pair(&self.n, f) {
            Some((p, q)) => {
                self.p = Some(p);
                self.q = Some(q);
                self.verified = true;
                true
            }
            None => false,
        }
    }
}

/// **Fermat's method**: `n = a² − b²` with `a = (p+q)/2`, `b = (q−p)/2`,
/// searching `a = ⌈√n⌉, ⌈√n⌉ + 1, …` for `max_iterations` steps.
pub fn fermat(n: &BigUint, max_iterations: u64) -> FactorAttackResult {
    let t0 = Instant::now();
    let mut res = FactorAttackResult::new("fermat", n);
    if n.is_even() {
        if n > &BigUint::from(2u32) {
            res.set_factor(BigUint::from(2u32));
        }
        res.seconds = secs(t0);
        return res;
    }
    let (mut a, exact) = isqrt_exact(n);
    if exact {
        res.set_factor(a);
        res.seconds = secs(t0);
        return res;
    }
    a += 1u32;
    let mut b2 = &a * &a - n;
    for i in 0..max_iterations {
        res.iterations = i + 1;
        let (b, exact) = isqrt_exact(&b2);
        if exact && res.set_factor(&a - &b) {
            break;
        }
        // (a + 1)² − n = b2 + 2a + 1
        b2 += &a * 2u32 + 1u32;
        a += 1u32;
    }
    res.seconds = secs(t0);
    res
}

/// Continued-fraction partial quotients of `num / den`.
fn continued_fraction(num: &BigUint, den: &BigUint) -> Vec<BigUint> {
    let (mut a, mut b) = (num.clone(), den.clone());
    let mut out = Vec::new();
    while !b.is_zero() {
        let (q, r) = a.div_rem(&b);
        out.push(q);
        a = b;
        b = r;
    }
    out
}

/// **Wiener's attack** on a small private exponent.
pub fn wiener(n: &BigUint, e: &BigUint) -> FactorAttackResult {
    let t0 = Instant::now();
    let mut res = FactorAttackResult::new("wiener", n);
    let cf = continued_fraction(e, n);
    // Convergents h/k: h = k in e·d − k·φ = 1 notation below is "kk".
    let (mut h_prev, mut h) = (BigUint::zero(), BigUint::one());
    let (mut k_prev, mut k) = (BigUint::one(), BigUint::zero());
    for a in &cf {
        let h_next = a * &h + &h_prev;
        let k_next = a * &k + &k_prev;
        (h_prev, h) = (h, h_next);
        (k_prev, k) = (k, k_next);
        res.iterations += 1;
        // Candidate: kk/d = h/k.
        let (kk, d) = (&h, &k);
        if kk.is_zero() || d.is_zero() {
            continue;
        }
        let ed1 = e * d - 1u32;
        let (phi, r) = ed1.div_rem(kk);
        if !r.is_zero() || phi >= *n {
            continue;
        }
        // x² − s·x + n with s = n − φ + 1 = p + q.
        let s: BigInt = BigInt::from(n.clone()) - BigInt::from(phi.clone()) + 1;
        if s.is_negative() {
            continue;
        }
        let disc: BigInt = &s * &s - BigInt::from(n.clone()) * 4;
        if disc.is_negative() {
            continue;
        }
        let (root, exact) = isqrt_exact(disc.magnitude());
        if !exact {
            continue;
        }
        let p: BigInt = (&s - BigInt::from(root)) / 2;
        let Some(p) = p.to_biguint() else { continue };
        if res.set_factor(p) {
            // Check e·d ≡ 1 (mod λ(n)) through a test encryption.
            let m = BigUint::from(0xC0FFEEu32) % n;
            if m.modpow(e, n).modpow(d, n) == m {
                res.d = Some(d.clone());
            } else {
                res.verified = false;
            }
            break;
        }
    }
    res.seconds = secs(t0);
    res
}

/// Outcome of an attack that recovers a plaintext.
#[derive(Clone, Debug, Serialize)]
pub struct MessageAttackResult {
    /// Attack name.
    pub attack: &'static str,
    /// The recovered message `m`.
    #[serde(with = "serde_big::opt_biguint")]
    pub message: Option<BigUint>,
    /// Re-encrypting `m` reproduced every ciphertext.
    pub verified: bool,
    /// A modulus factor found along the way (non-coprime moduli, or a
    /// ciphertext sharing a factor with `n`).
    #[serde(with = "serde_big::opt_biguint")]
    pub factor_found: Option<BigUint>,
    /// Extra detail (e.g. `k` for the cube-root attack).
    pub detail: String,
    /// Wall-clock seconds.
    pub seconds: f64,
}

impl MessageAttackResult {
    fn new(attack: &'static str) -> Self {
        MessageAttackResult {
            attack,
            message: None,
            verified: false,
            factor_found: None,
            detail: String::new(),
            seconds: 0.0,
        }
    }
}

/// Chinese remaindering of `x ≡ rᵢ (mod mᵢ)` for pairwise-coprime `mᵢ`.
fn crt(residues: &[(BigUint, BigUint)]) -> Option<(BigUint, BigUint)> {
    let mut x = BigUint::zero();
    let mut m = BigUint::one();
    for (r, mi) in residues {
        let inv = mod_inverse(&(&m % mi), mi)?;
        // x' = x + m·((r − x)·m⁻¹ mod mi)
        let diff = (r + mi - (&x % mi)) % mi;
        let t = diff * inv % mi;
        x += &m * t;
        m *= mi;
    }
    Some((x % &m, m))
}

/// **Håstad's broadcast attack**: `ciphertexts[i] = (cᵢ, nᵢ)` with
/// `cᵢ = mᵉ mod nᵢ`; needs at least `e` of them.
pub fn hastad_broadcast(e: u32, ciphertexts: &[(BigUint, BigUint)]) -> MessageAttackResult {
    let t0 = Instant::now();
    let mut res = MessageAttackResult::new("hastad-broadcast");
    if e == 0 || ciphertexts.len() < e as usize {
        res.detail = format!("need at least e = {e} ciphertexts");
        return res;
    }
    let used = &ciphertexts[..e as usize];
    // Non-coprime moduli leak a factor directly.
    for i in 0..used.len() {
        for j in i + 1..used.len() {
            let g = used[i].1.gcd(&used[j].1);
            if !g.is_one() && g != used[i].1 {
                res.factor_found = Some(g);
            }
        }
    }
    if res.factor_found.is_some() {
        res.detail = "moduli are not pairwise coprime".into();
        res.seconds = secs(t0);
        return res;
    }
    let residues: Vec<(BigUint, BigUint)> = used.to_vec();
    if let Some((c, _)) = crt(&residues) {
        if let Some(m) = exact_root(&c, e) {
            let eb = BigUint::from(e);
            res.verified = ciphertexts.iter().all(|(ci, ni)| &m.modpow(&eb, ni) == ci);
            res.message = Some(m);
        } else {
            res.detail = "CRT value is not a perfect e-th power (padding?)".into();
        }
    }
    res.seconds = secs(t0);
    res
}

/// **Common-modulus attack**: the same `m` encrypted under `(n, e₁)` and
/// `(n, e₂)` with `gcd(e₁, e₂) = 1`.
pub fn common_modulus(
    n: &BigUint,
    e1: &BigUint,
    c1: &BigUint,
    e2: &BigUint,
    c2: &BigUint,
) -> MessageAttackResult {
    let t0 = Instant::now();
    let mut res = MessageAttackResult::new("common-modulus");
    let (g, s1, s2) = ext_gcd(&BigInt::from(e1.clone()), &BigInt::from(e2.clone()));
    let pow_signed = |c: &BigUint, s: &BigInt| -> Result<BigUint, BigUint> {
        if s.is_negative() {
            match mod_inverse(c, n) {
                Some(ci) => Ok(ci.modpow(s.magnitude(), n)),
                None => Err(c.gcd(n)),
            }
        } else {
            Ok(c.modpow(s.magnitude(), n))
        }
    };
    let prod = pow_signed(c1, &s1).and_then(|a| pow_signed(c2, &s2).map(|b| a * b % n));
    match prod {
        Err(f) => {
            res.factor_found = Some(f);
            res.detail = "a ciphertext shares a factor with n".into();
        }
        Ok(mg) => {
            // mg = m^g; for g > 1 try an exact integer root.
            let g32 = g.to_u32().unwrap_or(0);
            let m = if g32 == 1 {
                Some(mg)
            } else {
                res.detail = format!("gcd(e1, e2) = {g}; trying the integer root");
                exact_root(&mg, g32)
            };
            if let Some(m) = m {
                res.verified = &m.modpow(e1, n) == c1 && &m.modpow(e2, n) == c2;
                res.message = Some(m);
            }
        }
    }
    res.seconds = secs(t0);
    res
}

/// **Small-exponent root**: find `m` with `mᵉ = c + k·n` for
/// `k = 0..=max_k` (textbook RSA with no padding and a short message).
pub fn small_e_root(c: &BigUint, e: u32, n: &BigUint, max_k: u64) -> MessageAttackResult {
    let t0 = Instant::now();
    let mut res = MessageAttackResult::new("small-e-root");
    let mut v = c.clone();
    for k in 0..=max_k {
        if let Some(m) = exact_root(&v, e) {
            res.verified = &m.modpow(&BigUint::from(e), n) == c;
            if res.verified {
                res.message = Some(m);
                res.detail = format!("m^e = c + {k}·n");
                break;
            }
        }
        v += n;
    }
    res.seconds = secs(t0);
    res
}

/// One modulus in a [`batch_gcd`] result.
#[derive(Clone, Debug, Serialize)]
pub struct BatchGcdEntry {
    /// Index into the input list.
    pub index: usize,
    /// Smaller factor.
    #[serde(with = "serde_big::biguint")]
    pub p: BigUint,
    /// Larger factor.
    #[serde(with = "serde_big::biguint")]
    pub q: BigUint,
}

/// Outcome of [`batch_gcd`].
#[derive(Clone, Debug, Serialize)]
pub struct BatchGcdResult {
    /// Moduli examined.
    pub moduli: usize,
    /// Factored moduli (all verified `p·q = nᵢ`).
    pub factored: Vec<BatchGcdEntry>,
    /// Indices of duplicated moduli (identical keys: nothing to learn
    /// from the gcd).
    pub duplicates: Vec<usize>,
    /// Wall-clock seconds.
    pub seconds: f64,
}

/// **Batch GCD**: find every modulus sharing a prime with another.
pub fn batch_gcd(moduli: &[BigUint]) -> BatchGcdResult {
    let t0 = Instant::now();
    let mut res = BatchGcdResult {
        moduli: moduli.len(),
        factored: Vec::new(),
        duplicates: Vec::new(),
        seconds: 0.0,
    };
    if moduli.len() < 2 {
        return res;
    }
    // Product tree: levels[0] = moduli, last level = [P].
    let mut levels: Vec<Vec<BigUint>> = vec![moduli.to_vec()];
    while levels.last().map(|l| l.len()).unwrap_or(0) > 1 {
        let prev = levels.last().expect("non-empty");
        let next: Vec<BigUint> = prev
            .chunks(2)
            .map(|c| {
                if c.len() == 2 {
                    &c[0] * &c[1]
                } else {
                    c[0].clone()
                }
            })
            .collect();
        levels.push(next);
    }
    // Remainder tree: P mod nᵢ² going down.
    let mut rems = levels.last().expect("root").clone();
    for level in levels.iter().rev().skip(1) {
        rems = level
            .iter()
            .enumerate()
            .map(|(i, x)| &rems[i / 2] % (x * x))
            .collect();
    }
    for (i, n) in moduli.iter().enumerate() {
        let g = (&rems[i] / n).gcd(n);
        if g.is_one() {
            continue;
        }
        if &g == n {
            // Both primes shared (or a duplicate): pairwise gcds.
            for (j, m) in moduli.iter().enumerate() {
                if i == j {
                    continue;
                }
                if m == n {
                    if !res.duplicates.contains(&i) {
                        res.duplicates.push(i);
                    }
                    continue;
                }
                let h = n.gcd(m);
                if let Some((p, q)) = verified_pair(n, h) {
                    res.factored.push(BatchGcdEntry { index: i, p, q });
                    break;
                }
            }
            continue;
        }
        if let Some((p, q)) = verified_pair(n, g) {
            res.factored.push(BatchGcdEntry { index: i, p, q });
        }
    }
    res.seconds = secs(t0);
    res
}

/// **Factor `n` from a known private exponent `d`.**
pub fn factor_from_private_exponent(
    n: &BigUint,
    e: &BigUint,
    d: &BigUint,
    seed: u64,
) -> FactorAttackResult {
    let t0 = Instant::now();
    let mut res = FactorAttackResult::new("private-exponent", n);
    let k = e * d - 1u32;
    if k.is_zero() || n.is_even() {
        if n.is_even() && n > &BigUint::from(2u32) {
            res.set_factor(BigUint::from(2u32));
        }
        res.seconds = secs(t0);
        return res;
    }
    let t = k.trailing_zeros().unwrap_or(0);
    let r = &k >> t;
    let mut rng = SmallRng::seed_from_u64(seed);
    let two = BigUint::from(2u32);
    let nm1 = n - 1u32;
    for _ in 0..200 {
        res.iterations += 1;
        let g = rng.gen_biguint_range(&two, &nm1);
        let gg = g.gcd(n);
        if !gg.is_one() {
            res.set_factor(gg);
            break;
        }
        let mut x = g.modpow(&r, n);
        if x.is_one() || x == nm1 {
            continue;
        }
        for _ in 0..t {
            let y = &x * &x % n;
            if y.is_one() {
                // x is a non-trivial square root of 1.
                res.set_factor((&x - 1u32).gcd(n));
                break;
            }
            if y == nm1 {
                break;
            }
            x = y;
        }
        if res.verified {
            break;
        }
    }
    res.seconds = secs(t0);
    res
}

// ── Coppersmith / Howgrave-Graham: partial knowledge of a prime factor ───────
//
// `f(x) = p̃ + x` with `p̃ = p_high·2^u`, unknown low part `x₀ < X = 2^u`:
// `f(x₀) = p ≡ 0 (mod p)`, `p ≥ N^β` with `β ≈ 1/2`.  Howgrave-Graham (1997)
// lattice, spanned by the coefficient vectors (column `k` scaled by `X^k`) of
//
//   g_i(x) = N^{m-i} f(x)^i     i = 0..m
//   h_j(x) = x^j f(x)^m         j = 1..t       (here t = m)
//
// of dimension `D = m + t + 1 = 2m + 1`.  Any root `x₀` of `f` modulo `p`
// is a root modulo `p^m` of every lattice polynomial; a reduced vector with
// `‖v‖ < p^m / √D` gives `h(x₀) = 0` over `Z`, and the integer roots of `h`
// are found exactly.  Asymptotically `X < N^{1/4}` (half the bits of `p`)
// is reached; at finite `m, t` the determinant bound is
// [`coppersmith_partial_p_reach_bits`].  Coppersmith, J. Cryptology 10
// (1997); Howgrave-Graham, IMA CC 1997; May, "Using LLL-reduction for
// solving RSA and factorization problems" (2009).

/// Which lattice reducer [`coppersmith_partial_p`] runs (compare
/// `HnpReduction` in `hnp_ecdsa`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum LatticeReduction {
    /// [`crate::cryptanalysis::lattice::lll_reduce`]: f64 Gram–Schmidt
    /// (documented for ≤ 30 dimensions and ≤ 256-bit entries).
    #[default]
    Lll,
    /// [`crate::cryptanalysis::lattice::lll_reduce_hp`]: 2048-bit
    /// fixed-point Gram–Schmidt.
    LllHp,
    /// [`crate::cryptanalysis::lattice::lll_compress`]: iterated compression
    /// with an exact final check.
    Compress,
    /// [`crate::cryptanalysis::lattice_fplll::fplll_lll_reduce`]: the system
    /// libfplll (LGPL, dynamically linked), with the exact integer check of
    /// `lattice::is_lll_reduced` as a mandatory postcondition.
    #[cfg(feature = "fplll")]
    Fplll,
}

/// Lovász parameter used for the Coppersmith lattices.
pub const COPPERSMITH_DELTA: f64 = 0.99;

impl LatticeReduction {
    /// Reduce `basis` in place with this routine at [`COPPERSMITH_DELTA`].
    pub fn reduce(self, basis: &mut [Vec<BigInt>]) -> Result<(), &'static str> {
        match self {
            LatticeReduction::Lll => lll_reduce(basis, COPPERSMITH_DELTA),
            LatticeReduction::LllHp => lll_reduce_hp(basis, COPPERSMITH_DELTA),
            LatticeReduction::Compress => lll_compress(basis, COPPERSMITH_DELTA),
            #[cfg(feature = "fplll")]
            LatticeReduction::Fplll => {
                crate::cryptanalysis::lattice_fplll::fplll_lll_reduce(basis, COPPERSMITH_DELTA)
            }
        }
    }
}

/// Coefficients (low degree first) of `(a + x)^e`.
fn linear_power(a: &BigInt, e: u32) -> Vec<BigInt> {
    let mut poly = vec![BigInt::one()];
    for _ in 0..e {
        let mut next = vec![BigInt::zero(); poly.len() + 1];
        for (k, c) in poly.iter().enumerate() {
            next[k] += c * a;
            next[k + 1] += c;
        }
        poly = next;
    }
    poly
}

/// The Howgrave-Graham lattice (rows are basis vectors, dimension `2m+1`)
/// for `f(x) = p_high·2^unknown_bits + x`, `X = 2^unknown_bits`, `t = m`.
pub fn coppersmith_partial_p_lattice(
    n: &BigUint,
    p_high: &BigUint,
    unknown_bits: u32,
    m: u32,
) -> Vec<Vec<BigInt>> {
    let t = m;
    let dim = (m + t + 1) as usize;
    let n_i = BigInt::from(n.clone());
    let a = BigInt::from(p_high.clone()) << unknown_bits;
    let x_pows: Vec<BigInt> = (0..dim as u32)
        .map(|k| BigInt::one() << (unknown_bits * k))
        .collect();
    let scaled = |poly: &[BigInt], shift: usize| -> Vec<BigInt> {
        let mut row = vec![BigInt::zero(); dim];
        for (k, c) in poly.iter().enumerate() {
            row[k + shift] = c * &x_pows[k + shift];
        }
        row
    };
    let mut rows = Vec::with_capacity(dim);
    for i in 0..=m {
        let nm = num_traits::pow::pow(n_i.clone(), (m - i) as usize);
        let poly: Vec<BigInt> = linear_power(&a, i).into_iter().map(|c| c * &nm).collect();
        rows.push(scaled(&poly, 0));
    }
    let fm = linear_power(&a, m);
    for j in 1..=t {
        rows.push(scaled(&fm, j as usize));
    }
    rows
}

fn poly_eval(c: &[BigInt], x: &BigInt) -> BigInt {
    c.iter().rev().fold(BigInt::zero(), |acc, k| acc * x + k)
}

/// Integers `f` such that a real root of `c` lies in `[f, f+1]`, for the
/// real roots of `c` in `[lo, hi]` (`c` of degree ≥ 1, highest coefficient
/// non-zero).  Recurses on the derivative: between consecutive critical
/// points the polynomial is monotone, so a sign change is bisected.
fn real_root_floors(c: &[BigInt], lo: &BigInt, hi: &BigInt) -> Vec<BigInt> {
    let deg = c.len() - 1;
    if deg == 1 {
        let f = (-&c[0]).div_floor(&c[1]);
        return vec![f];
    }
    let dc: Vec<BigInt> = (1..=deg).map(|k| &c[k] * BigInt::from(k)).collect();
    let mut cuts: Vec<BigInt> = vec![lo.clone(), hi.clone()];
    for f in real_root_floors(&dc, lo, hi) {
        for g in [f.clone(), f + 1] {
            if &g >= lo && &g <= hi {
                cuts.push(g);
            }
        }
    }
    cuts.sort();
    cuts.dedup();
    let mut out: Vec<BigInt> = Vec::new();
    let vals: Vec<BigInt> = cuts.iter().map(|x| poly_eval(c, x)).collect();
    for (idx, v) in vals.iter().enumerate() {
        if v.is_zero() {
            out.push(cuts[idx].clone());
        }
    }
    for w in 0..cuts.len().saturating_sub(1) {
        let (va, vb) = (&vals[w], &vals[w + 1]);
        if va.is_zero() || vb.is_zero() || va.is_positive() == vb.is_positive() {
            continue;
        }
        let (mut l, mut h) = (cuts[w].clone(), cuts[w + 1].clone());
        while &h - &l > BigInt::one() {
            let mid: BigInt = (&l + &h) >> 1;
            let vm = poly_eval(c, &mid);
            if vm.is_zero() {
                l = mid;
                break;
            }
            if vm.is_positive() == va.is_positive() {
                l = mid;
            } else {
                h = mid;
            }
        }
        out.push(l);
    }
    out.sort();
    out.dedup();
    out
}

/// All integer roots of `coeffs` (low degree first) in `[0, hi]`, exactly.
/// An identically-zero polynomial has no enumerable roots and yields none.
fn integer_roots_in_range(coeffs: &[BigInt], hi: &BigInt) -> Vec<BigInt> {
    let mut c: Vec<BigInt> = coeffs.to_vec();
    while c.last().is_some_and(|x| x.is_zero()) {
        c.pop();
    }
    let mut roots = Vec::new();
    if c.is_empty() {
        return roots;
    }
    if c[0].is_zero() {
        roots.push(BigInt::zero());
        while c.first().is_some_and(|x| x.is_zero()) {
            c.remove(0);
        }
    }
    if c.len() >= 2 {
        let zero = BigInt::zero();
        let mut cand: Vec<BigInt> = vec![zero.clone(), hi.clone()];
        for f in real_root_floors(&c, &zero, hi) {
            cand.push(f.clone());
            cand.push(f + 1);
        }
        for x in cand {
            if x >= zero && &x <= hi && poly_eval(&c, &x).is_zero() {
                roots.push(x);
            }
        }
    }
    roots.sort();
    roots.dedup();
    roots
}

/// From a reduced Howgrave-Graham basis: read the first vector as a
/// polynomial over `Z`, find its integer roots below `X = 2^unknown_bits`,
/// and return the factor pair for the first root with `p·q = n`.
pub fn coppersmith_recover_from_reduced(
    n: &BigUint,
    p_high: &BigUint,
    unknown_bits: u32,
    reduced: &[Vec<BigInt>],
) -> FactorAttackResult {
    let t0 = Instant::now();
    let mut res = FactorAttackResult::new("coppersmith-partial-p", n);
    res.iterations = reduced.len() as u64;
    if let Some(v) = reduced.first() {
        let mut coeffs = Vec::with_capacity(v.len());
        let mut exact = true;
        for (k, e) in v.iter().enumerate() {
            let xk = BigInt::one() << (unknown_bits as usize * k);
            let (q, r) = e.div_rem(&xk);
            exact &= r.is_zero();
            coeffs.push(q);
        }
        if exact {
            let hi = (BigInt::one() << unknown_bits) - 1;
            let base = p_high << unknown_bits;
            for r in integer_roots_in_range(&coeffs, &hi) {
                if let Some(r) = r.to_biguint() {
                    if res.set_factor(&base + r) {
                        break;
                    }
                }
            }
        }
    }
    res.seconds = secs(t0);
    res
}

/// **Howgrave-Graham partial-`p` recovery**: given `n = p·q` (`p ≈ √n`) and
/// the high bits `p_high` of `p` (`p = p_high·2^unknown_bits + x₀`,
/// `0 ≤ x₀ < 2^unknown_bits`), build the lattice of order `m` (`t = m`),
/// reduce it with `reduce`, and recover `x₀` from the first vector.
///
/// Never reports a factor unless `n mod p = 0` and `p·q = n` hold; the
/// function sees only `n` and `p_high`.  Reach: `unknown_bits` up to about
/// `⌊log₂ n / 4⌋` as `m` grows ([`coppersmith_partial_p_reach_bits`] at
/// finite `m`); beyond it the result is a failure, not a guess.
pub fn coppersmith_partial_p(
    n: &BigUint,
    p_high: &BigUint,
    unknown_bits: u32,
    m: u32,
    reduce: LatticeReduction,
) -> FactorAttackResult {
    let t0 = Instant::now();
    let mut res = FactorAttackResult::new("coppersmith-partial-p", n);
    if m == 0 || unknown_bits > 8192 || n < &BigUint::from(4u32) {
        res.seconds = secs(t0);
        return res;
    }
    let mut basis = coppersmith_partial_p_lattice(n, p_high, unknown_bits, m);
    let dim = basis.len() as u64;
    if reduce.reduce(&mut basis).is_ok() {
        res = coppersmith_recover_from_reduced(n, p_high, unknown_bits, &basis);
    }
    res.iterations = dim;
    res.seconds = secs(t0);
    res
}

/// Largest `log₂ X` (unknown bits, real-valued) for which the
/// Howgrave-Graham lattice of order `m`, `t` guarantees a short vector,
/// given `log₂ n`, `log₂ p` and the LLL parameter `delta`:
/// `(D-1)/4·log₂(4/(4δ-1)) + log₂(det)/D < m·log₂ p − ½ log₂ D` with
/// `log₂ det = m(m+1)/2·log₂ n + (D-1)D/2·log₂ X`, `D = m + t + 1`.
pub fn coppersmith_partial_p_reach_bits(
    log2_n: f64,
    log2_p: f64,
    m: u32,
    t: u32,
    delta: f64,
) -> f64 {
    let d = (m + t + 1) as f64;
    let mf = m as f64;
    let c = (4.0 / (4.0 * delta - 1.0)).log2();
    let slack =
        mf * log2_p - 0.5 * d.log2() - (d - 1.0) / 4.0 * c - log2_n * mf * (mf + 1.0) / (2.0 * d);
    2.0 * slack / (d - 1.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn big(s: &str) -> BigUint {
        s.parse().unwrap()
    }

    // Two 64-bit primes and friends for fast tests.
    const P: &str = "18446744073709551557"; // largest prime < 2^64
    const Q: &str = "18446744073709551533";

    #[test]
    fn fermat_splits_close_primes() {
        let n = big(P) * big(Q);
        let r = fermat(&n, 10);
        assert!(r.verified);
        assert_eq!(r.p.unwrap(), big(Q));
    }

    #[test]
    fn wiener_recovers_small_d() {
        // p, q ~ 2^64; choose d tiny, e = d⁻¹ mod φ.
        let (p, q) = (big(P), big("18446744073709551253"));
        let n = &p * &q;
        let phi = (&p - 1u32) * (&q - 1u32);
        let d = BigUint::from(1_000_003u64); // < n^{1/4}/3 ≈ 1.4e9
        let e = mod_inverse(&d, &phi).expect("coprime");
        let r = wiener(&n, &e);
        assert!(r.verified, "{r:?}");
        assert_eq!(r.d.unwrap(), d);
    }

    #[test]
    fn hastad_recovers_broadcast_message() {
        let ns = [
            big("18446744073709551557") * big("18446744073709551533"),
            big("18446744073709551521") * big("18446744073709551437"),
            big("18446744073709551427") * big("18446744073709551359"),
        ];
        let m = big("123456789012345678901234567890");
        let cts: Vec<(BigUint, BigUint)> = ns
            .iter()
            .map(|n| (m.modpow(&BigUint::from(3u32), n), n.clone()))
            .collect();
        let r = hastad_broadcast(3, &cts);
        assert!(r.verified);
        assert_eq!(r.message.unwrap(), m);
    }

    #[test]
    fn common_modulus_recovers_message() {
        let n = big(P) * big(Q);
        let m = big("987654321987654321");
        let (e1, e2) = (BigUint::from(65537u32), BigUint::from(17u32));
        let c1 = m.modpow(&e1, &n);
        let c2 = m.modpow(&e2, &n);
        let r = common_modulus(&n, &e1, &c1, &e2, &c2);
        assert!(r.verified);
        assert_eq!(r.message.unwrap(), m);
    }

    #[test]
    fn small_e_root_with_and_without_wrap() {
        let n = big(P) * big(Q);
        let m = BigUint::from(1_000_000u32);
        let c = m.modpow(&BigUint::from(3u32), &n);
        let r = small_e_root(&c, 3, &n, 0);
        assert_eq!(r.message.unwrap(), m);
        // m³ slightly above n: needs k ≥ 1.
        let m2 = n.nth_root(3) + 5u32;
        let c2 = m2.modpow(&BigUint::from(3u32), &n);
        let r2 = small_e_root(&c2, 3, &n, 10);
        assert!(r2.verified);
        assert_eq!(r2.message.unwrap(), m2);
    }

    #[test]
    fn batch_gcd_finds_shared_primes() {
        let shared = big(P);
        let moduli = vec![
            &shared * big(Q),
            big("18446744073709551521") * big("18446744073709551437"),
            &shared * big("18446744073709551427"),
            big("18446744073709551359") * big("18446744073709551337"),
        ];
        let r = batch_gcd(&moduli);
        let idx: Vec<usize> = r.factored.iter().map(|e| e.index).collect();
        assert_eq!(idx, vec![0, 2]);
        for e in &r.factored {
            assert_eq!(&e.p * &e.q, moduli[e.index]);
        }
    }

    #[test]
    fn private_exponent_reveals_factors() {
        let (p, q) = (big(P), big(Q));
        let n = &p * &q;
        let phi = (&p - 1u32) * (&q - 1u32);
        let e = BigUint::from(65537u32);
        let d = mod_inverse(&e, &phi).unwrap();
        let r = factor_from_private_exponent(&n, &e, &d, 1);
        assert!(r.verified);
        assert_eq!(r.p.unwrap(), q);
    }
}

#[cfg(test)]
mod coppersmith_tests {
    use super::*;
    use crate::cryptanalysis::lattice::gram_determinant;
    use rand::rngs::StdRng;

    /// Deterministic probable prime with exactly `bits` bits (fixed MR bases).
    fn seeded_prime(rng: &mut StdRng, bits: u64) -> BigUint {
        let bases = [2u32, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
        loop {
            let mut c = rng.gen_biguint(bits);
            c |= BigUint::one() << (bits - 1);
            c |= BigUint::one();
            let nm1 = &c - 1u32;
            let s = nm1.trailing_zeros().unwrap();
            let d = &nm1 >> s;
            let composite = bases.iter().any(|&a| {
                let a = BigUint::from(a);
                if (&c % &a).is_zero() {
                    return c != a;
                }
                let mut x = a.modpow(&d, &c);
                if x.is_one() || x == nm1 {
                    return false;
                }
                for _ in 1..s {
                    x = (&x * &x) % &c;
                    if x == nm1 {
                        return false;
                    }
                }
                true
            });
            if !composite {
                return c;
            }
        }
    }

    /// (n, p, q) with p < q, both 128-bit, from a frozen seed.
    fn seeded_256_bit_modulus() -> (BigUint, BigUint, BigUint) {
        let mut rng = StdRng::seed_from_u64(0xC0DE_C0DE_2026_1129);
        let a = seeded_prime(&mut rng, 128);
        let b = seeded_prime(&mut rng, 128);
        let (p, q) = if a < b { (a, b) } else { (b, a) };
        (&p * &q, p, q)
    }

    #[test]
    fn partial_p_recovers_seeded_256_bit_modulus() {
        let (n, p, q) = seeded_256_bit_modulus();
        // finite-m bound for m = 3 at 256-bit n is about 54 unknown bits.
        let bound = coppersmith_partial_p_reach_bits(256.0, 128.0, 3, 3, COPPERSMITH_DELTA);
        assert!(bound > 48.0 && bound < 64.0, "{bound}");
        let u = 40u32;
        let p_high = &p >> u as usize;
        let r = coppersmith_partial_p(&n, &p_high, u, 3, LatticeReduction::Compress);
        assert!(r.verified, "{r:?}");
        assert_eq!(&r.p.clone().unwrap() * &r.q.clone().unwrap(), n);
        assert_eq!(r.p.unwrap(), p);
        assert_eq!(r.q.unwrap(), q);
        // The other reducers must never claim a factor they did not verify.
        for red in [LatticeReduction::Lll, LatticeReduction::LllHp] {
            let r = coppersmith_partial_p(&n, &p_high, u, 3, red);
            if r.verified {
                assert_eq!(&r.p.unwrap() * &r.q.unwrap(), n);
            }
        }
    }

    #[test]
    fn partial_p_fails_beyond_reach_and_never_leaks() {
        let (n, p, _q) = seeded_256_bit_modulus();
        // 100 unknown bits of a 128-bit p: far beyond N^{1/4} = 64 bits.
        let u = 100u32;
        let p_high = &p >> u as usize;
        for red in [LatticeReduction::Compress, LatticeReduction::LllHp] {
            let r = coppersmith_partial_p(&n, &p_high, u, 3, red);
            assert!(
                !r.verified && r.p.is_none() && r.q.is_none(),
                "{red:?}: {r:?}"
            );
        }
        // Garbage high bits: no factor, no panic.
        let r = coppersmith_partial_p(
            &n,
            &BigUint::from(12345u32),
            40,
            3,
            LatticeReduction::Compress,
        );
        assert!(!r.verified);
    }

    #[test]
    fn partial_p_lattice_has_the_expected_shape_and_volume() {
        let (n, p, _q) = seeded_256_bit_modulus();
        let (m, u) = (2u32, 20u32);
        let basis = coppersmith_partial_p_lattice(&n, &(&p >> u as usize), u, m);
        let d = (2 * m + 1) as usize;
        assert_eq!(basis.len(), d);
        assert!(basis.iter().all(|r| r.len() == d));
        // Triangular: det = N^{m(m+1)/2} · X^{(D-1)D/2}.
        let det = num_traits::pow::pow(BigInt::from(n.clone()), (m * (m + 1) / 2) as usize)
            << (u as usize * (d - 1) * d / 2);
        assert_eq!(gram_determinant(&basis).unwrap(), &det * &det);
    }

    #[test]
    fn integer_root_finder_is_exact() {
        let b = |x: i64| BigInt::from(x);
        // (x-5)(x-1000)(x+3)(x-2^70)
        let mut poly = vec![b(1)];
        for r in [b(-5), b(-1000), b(3), -(BigInt::one() << 70usize)] {
            let mut next = vec![BigInt::zero(); poly.len() + 1];
            for (k, c) in poly.iter().enumerate() {
                next[k] += c * &r;
                next[k + 1] += c;
            }
            poly = next;
        }
        let hi = (BigInt::one() << 71) - 1;
        let roots = integer_roots_in_range(&poly, &hi);
        assert_eq!(roots, vec![b(5), b(1000), BigInt::one() << 70]);
        // x^2 (x - 7): root 0 and 7.
        assert_eq!(
            integer_roots_in_range(&[b(0), b(0), b(-7), b(1)], &hi),
            vec![b(0), b(7)]
        );
        // x^2 - 2: no integer root.  (x-9)^2 (x-100): 9 and 100.
        assert!(integer_roots_in_range(&[b(-2), b(0), b(1)], &hi).is_empty());
        // (x^2 - 18x + 81)(x - 100) = x^3 - 118x^2 + 1881x - 8100
        let dbl = [b(-8100), b(1881), b(-118), b(1)];
        assert_eq!(integer_roots_in_range(&dbl, &hi), vec![b(9), b(100)]);
        // Zero polynomial and constants.
        assert!(integer_roots_in_range(&[b(0), b(0)], &hi).is_empty());
        assert!(integer_roots_in_range(&[b(5)], &hi).is_empty());
    }

    #[test]
    fn reach_bound_grows_with_m_and_stays_below_the_asymptote() {
        let r = |m| coppersmith_partial_p_reach_bits(511.7, 255.8, m, m, COPPERSMITH_DELTA);
        assert!(r(3) < r(4) && r(4) < r(5) && r(5) < 511.7 / 4.0);
    }

    /// RSA-155 constants as in coprsa/make_seeds.py.
    #[cfg(feature = "fplll")]
    const RSA155_N: &str = "10941738641570527421809707322040357612003732945449205990913842131476349984288934784717997257891267332497625752899781833797076537244027146743531593354333897";
    #[cfg(feature = "fplll")]
    const RSA155_P: &str =
        "102639592829741105772054196573991675900716567808038066803341933521790711307779";

    #[cfg(feature = "fplll")]
    #[test]
    fn rsa155_partial_p_m4_via_fplll() {
        let n: BigUint = RSA155_N.parse().unwrap();
        let p: BigUint = RSA155_P.parse().unwrap();
        let u = 112u32; // m = 4 reach on public RSA-155 (RESULTS.md H2)
        let p_high = &p >> u as usize;
        let t = Instant::now();
        let r = coppersmith_partial_p(&n, &p_high, u, 4, LatticeReduction::Fplll);
        eprintln!("fplll m=4 u={u}: {:.3} s", t.elapsed().as_secs_f64());
        assert!(r.verified, "{r:?}");
        assert_eq!(r.p.clone().unwrap(), p);
        assert_eq!(&r.p.unwrap() * &r.q.unwrap(), n);
        // Beyond the reach: no factor, no leak.
        let u = 128u32;
        let r = coppersmith_partial_p(&n, &(&p >> u as usize), u, 4, LatticeReduction::Fplll);
        assert!(!r.verified && r.p.is_none());
    }

    /// Same instance through `Compress` for the wall comparison.
    #[cfg(feature = "fplll")]
    #[test]
    #[ignore = "timing comparison, run with --ignored --nocapture"]
    fn rsa155_partial_p_m4_compress_wall() {
        let n: BigUint = RSA155_N.parse().unwrap();
        let p: BigUint = RSA155_P.parse().unwrap();
        let u = 112u32;
        let t = Instant::now();
        let r = coppersmith_partial_p(&n, &(&p >> u as usize), u, 4, LatticeReduction::Compress);
        eprintln!("compress m=4 u={u}: {:.3} s", t.elapsed().as_secs_f64());
        assert!(r.verified);
    }

    /// Dim 41 (m = 20, u = 122): the exact check alone costs about 65 s.
    #[cfg(feature = "fplll")]
    #[test]
    #[ignore = "dim 41: exact check about 65 s"]
    fn rsa155_partial_p_dim41_via_fplll() {
        let n: BigUint = RSA155_N.parse().unwrap();
        let p: BigUint = RSA155_P.parse().unwrap();
        let u = 122u32;
        let t = Instant::now();
        let r = coppersmith_partial_p(&n, &(&p >> u as usize), u, 20, LatticeReduction::Fplll);
        eprintln!("fplll dim41 u={u}: {:.3} s", t.elapsed().as_secs_f64());
        assert!(r.verified, "{r:?}");
        assert_eq!(r.p.unwrap(), p);
    }
}
