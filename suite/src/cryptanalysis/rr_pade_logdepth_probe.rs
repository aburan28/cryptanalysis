//! RR-Padé `m >= 4` Log-Depth Rational Remainder Degree Probe & Higher-Arity Pure-IC Solver.
//!
//! Strict ECDLP Research Guardrails (`ecdlp-index-calculus-only`):
//! 1. **Strictly Ordinary Non-Special Prime-Field Curves Only:** Every curve `E/F_p : y^2 = x^3 + a x + b`
//!    asserts `p > 3` prime, `Delta(E) != 0 mod p`, `j(E) != 0, 1728 mod p`, prime group order `n != p`,
//!    non-supersingular trace `t != 0 mod p`, non-`F_p`-isogenous to `j in {0, 1728}` (both via Frobenius
//!    discriminant `4 p - t^2` not in `{u^2, 3 u^2}` and direct `j in {0, 1728}` twist point-count check),
//!    MOV embedding degree `k_emb >= 25`, and Pure-IC factor-base bound `|B| < 0.48 * sqrt(n)`.
//! 2. **100% Pure Algebraic Index Calculus Only:** Zero BSGS, Pollard rho/kangaroo, distinguished-point walks,
//!    birthday/MITM/Wagner group-sum collision tables, or `0..p` field root scans. Univariate root extraction
//!    uses purely algebraic Cantor-Zassenhaus (`cz_rational_roots`), polynomial elimination uses `RR-Padé-m`
//!    and `f4_fp::f4`, and Stage 3 uses sparse modular linear algebra over `Z/nZ` with `[x]G == Q` verification.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use super::f4_fp::{
    addmod, eval, f4, invmod, mulmod, normalise, powmod, with_field_op_counting, F4Options,
    FieldOpCounts, Ordering, Poly,
};

/// Affine point on `E(F_p)`, with `None` representing the point at infinity `O`.
pub type AffinePoint = Option<(u64, u64)>;

/// Univariate polynomial over `F_p` in ascending degree order `coeffs[k] * T^k`, trimmed of trailing zeros.
pub type UniPoly = Vec<u64>;

/// Multivariate polynomial map `exponent_vec -> coeff` over `F_p` (internal exact accumulator).
type MultiMap = BTreeMap<Vec<u32>, u64>;

#[inline]
fn submod(a: u64, b: u64, p: u64) -> u64 {
    if b == 0 {
        a % p
    } else {
        addmod(a % p, p - (b % p), p)
    }
}

#[inline]
fn negmod(a: u64, p: u64) -> u64 {
    let r = a % p;
    if r == 0 {
        0
    } else {
        submod(0, r, p)
    }
}

/// Deterministic primality check for 64-bit integers.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    if n.is_multiple_of(3) {
        return n == 3;
    }
    let mut d = 5u64;
    while d.saturating_mul(d) <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

fn is_perfect_square_i128(v: i128) -> bool {
    if v < 0 {
        return false;
    }
    if v <= 1 {
        return true;
    }
    let mut x = (v as f64).sqrt() as i128;
    while (x + 1) * (x + 1) <= v {
        x += 1;
    }
    while x * x > v {
        x -= 1;
    }
    x * x == v
}

/// Legendre symbol `(a | p)` in `{-1, 0, 1}`.
pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let e = powmod(r, (p - 1) / 2, p);
    if e == 1 {
        1
    } else {
        -1
    }
}

/// Deterministic Tonelli-Shanks square root modulo prime `p`, returning the smaller root in `[0, p/2]`.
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
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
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

/// Certified strictly ordinary non-special prime-field elliptic curve `E/F_p : y^2 = x^3 + a x + b`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CertifiedOrdinaryCurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub trace: i64,
    pub discriminant: u64,
    pub j_invariant: u64,
    pub min_checked_embedding_degree: u32,
}

impl CertifiedOrdinaryCurveFp {
    /// Construct and programmatically certify all `ecdlp-index-calculus-only` Rule-1 curve invariants.
    pub fn new(p: u64, a_in: u64, b_in: u64) -> Result<Self, String> {
        if !is_prime_u64(p) || p <= 3 {
            return Err(format!("p={p} must be a prime > 3"));
        }
        let a = a_in % p;
        let b = b_in % p;
        let a3 = mulmod(mulmod(a, a, p), a, p);
        let b2 = mulmod(b, b, p);
        let four_a3 = mulmod(4 % p, a3, p);
        let twentyseven_b2 = mulmod(27 % p, b2, p);
        let denom = addmod(four_a3, twentyseven_b2, p);
        let disc = negmod(mulmod(16 % p, denom, p), p);
        if disc == 0 || denom == 0 {
            return Err(format!("singular curve Delta == 0 mod {p}"));
        }
        let j_num = mulmod(1728 % p, four_a3, p);
        let j_inv = mulmod(j_num, invmod(denom, p), p);
        if j_inv == 0 || j_inv == (1728 % p) {
            return Err(format!("excluded special j-invariant j={j_inv} mod {p}"));
        }

        let mut order = 1u64;
        for x in 0..p {
            let rhs = addmod(
                addmod(mulmod(mulmod(x, x, p), x, p), mulmod(a, x, p), p),
                b,
                p,
            );
            match legendre_symbol(rhs, p) {
                0 => order += 1,
                1 => order += 2,
                _ => {}
            }
        }
        let trace = (p as i64) + 1 - (order as i64);
        if trace.rem_euclid(p as i64) == 0 {
            return Err(format!("excluded supersingular curve t={trace} mod {p}"));
        }
        if order == p {
            return Err(format!("excluded anomalous curve #E(F_p) == p == {p}"));
        }
        if !is_prime_u64(order) {
            return Err(format!("expected prime curve order, got n={order}"));
        }

        // Non-F_p-isogenous to j in {0, 1728}: check Frobenius discriminant 4p - t^2 not in {u^2, 3 u^2}.
        let disc_frob = 4i128 * (p as i128) - (trace as i128) * (trace as i128);
        if disc_frob <= 0 || is_perfect_square_i128(disc_frob) {
            return Err(format!(
                "excluded curve F_p-isogenous to j=1728 (4p - t^2 = {disc_frob})"
            ));
        }
        if disc_frob % 3 == 0 && is_perfect_square_i128(disc_frob / 3) {
            return Err(format!(
                "excluded curve F_p-isogenous to j=0 (4p - t^2 = {disc_frob})"
            ));
        }

        // MOV embedding degree check: p^k != 1 mod n for all 1 <= k < 25.
        let mut acc = 1u64;
        let max_k = 25u32.min((order - 1) as u32);
        for k in 1..max_k {
            acc = ((acc as u128 * p as u128) % (order as u128)) as u64;
            if acc == 1 {
                return Err(format!("excluded low MOV embedding degree k={k}"));
            }
        }

        Ok(Self {
            p,
            a,
            b,
            n: order,
            trace,
            discriminant: disc,
            j_invariant: j_inv,
            min_checked_embedding_degree: max_k,
        })
    }

    /// Re-assert strict Rule-1 invariants prior to running any Pure-IC decomposition or benchmark.
    pub fn assert_strict_ordinary_guardrails(&self, fb_size: usize) {
        assert!(self.discriminant != 0, "Delta(E) must be nonzero mod p");
        assert!(
            self.j_invariant != 0 && self.j_invariant != (1728 % self.p),
            "j(E) must not be 0 or 1728 mod p"
        );
        assert!(
            self.trace.rem_euclid(self.p as i64) != 0,
            "supersingular curve excluded"
        );
        assert!(
            self.n != self.p && is_prime_u64(self.n),
            "prime non-anomalous order required"
        );
        let disc_frob = 4i128 * (self.p as i128) - (self.trace as i128) * (self.trace as i128);
        assert!(
            !is_perfect_square_i128(disc_frob)
                && !(disc_frob % 3 == 0 && is_perfect_square_i128(disc_frob / 3)),
            "curve must not be F_p-isogenous to j in {{0, 1728}}"
        );
        let bound = 0.48 * (self.n as f64).sqrt();
        assert!(
            (fb_size as f64) < bound,
            "Pure-IC factor-base bound violated: |B|={fb_size} >= 0.48*sqrt({})={bound:.2}",
            self.n
        );
    }

    #[inline]
    pub fn eval_rhs(&self, x: u64) -> u64 {
        let p = self.p;
        let x2 = mulmod(x, x, p);
        let x3 = mulmod(x2, x, p);
        addmod(addmod(x3, mulmod(self.a, x, p), p), self.b, p)
    }

    #[inline]
    pub fn on_curve(&self, pt: AffinePoint) -> bool {
        match pt {
            None => true,
            Some((x, y)) => mulmod(y, y, self.p) == self.eval_rhs(x % self.p),
        }
    }

    #[inline]
    pub fn neg(&self, pt: AffinePoint) -> AffinePoint {
        pt.map(|(x, y)| (x, negmod(y, self.p)))
    }

    pub fn add(&self, p1: AffinePoint, p2: AffinePoint) -> AffinePoint {
        let (x1, y1) = match p1 {
            None => return p2,
            Some(v) => v,
        };
        let (x2, y2) = match p2 {
            None => return p1,
            Some(v) => v,
        };
        let p = self.p;
        let lam = if x1 == x2 {
            if addmod(y1, y2, p) == 0 {
                return None;
            }
            let num = addmod(mulmod(3 % p, mulmod(x1, x1, p), p), self.a, p);
            let den = addmod(y1, y1, p);
            mulmod(num, invmod(den, p), p)
        } else {
            mulmod(submod(y2, y1, p), invmod(submod(x2, x1, p), p), p)
        };
        let x3 = submod(submod(mulmod(lam, lam, p), x1, p), x2, p);
        let y3 = submod(mulmod(lam, submod(x1, x3, p), p), y1, p);
        Some((x3, y3))
    }

    pub fn mul(&self, pt: AffinePoint, scalar: u64) -> AffinePoint {
        let mut k = scalar % self.n;
        let mut acc: AffinePoint = None;
        let mut cur = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, cur);
            }
            k >>= 1;
            if k > 0 {
                cur = self.add(cur, cur);
            }
        }
        acc
    }
}

/// Deterministically select the first certified strictly ordinary prime-order curve over `F_p`.
pub fn certified_ordinary_curve_for_prime(p: u64) -> CertifiedOrdinaryCurveFp {
    for a in 1..80u64 {
        for b in 1..80u64 {
            if let Ok(c) = CertifiedOrdinaryCurveFp::new(p, a, b) {
                return c;
            }
        }
    }
    panic!("failed to locate certified ordinary prime-order curve over F_{p}");
}

/// Deterministically select the canonical certified ordinary curve over `F_7681`
/// (`7681 - 1 = 2^9 * 3 * 5`, supporting Kummer subgroups and split Dickson `T_2` fibers up to `D_64`).
pub fn certified_benchmark_curve_7681() -> CertifiedOrdinaryCurveFp {
    certified_ordinary_curve_for_prime(7681)
}

// ── Univariate Polynomial Arithmetic & Cantor-Zassenhaus Root Extraction ──

fn uni_trim(mut a: UniPoly) -> UniPoly {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}

fn uni_eval(a: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in a.iter().rev() {
        acc = addmod(mulmod(acc, x, p), c, p);
    }
    acc
}

fn uni_add(a: &[u64], b: &[u64], p: u64) -> UniPoly {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let ai = a.get(i).copied().unwrap_or(0);
        let bi = b.get(i).copied().unwrap_or(0);
        *slot = if ai == 0 {
            bi
        } else if bi == 0 {
            ai
        } else {
            addmod(ai, bi, p)
        };
    }
    uni_trim(out)
}

fn uni_sub(a: &[u64], b: &[u64], p: u64) -> UniPoly {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let ai = a.get(i).copied().unwrap_or(0);
        let bi = b.get(i).copied().unwrap_or(0);
        *slot = if bi == 0 {
            ai
        } else if ai == 0 {
            negmod(bi, p)
        } else {
            submod(ai, bi, p)
        };
    }
    uni_trim(out)
}

fn uni_mul(a: &[u64], b: &[u64], p: u64) -> UniPoly {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            let prod = mulmod(ai, bj, p);
            out[i + j] = if out[i + j] == 0 {
                prod
            } else {
                addmod(out[i + j], prod, p)
            };
        }
    }
    uni_trim(out)
}

fn uni_monic(a: &[u64], p: u64) -> UniPoly {
    let mut v = uni_trim(a.to_vec());
    if let Some(&lc) = v.last() {
        if lc != 1 {
            let inv = invmod(lc, p);
            for c in &mut v {
                if *c != 0 {
                    *c = mulmod(*c, inv, p);
                }
            }
        }
    }
    v
}

fn uni_divrem(a: &[u64], b_in: &[u64], p: u64) -> (UniPoly, UniPoly) {
    let b = uni_trim(b_in.to_vec());
    assert!(!b.is_empty(), "division by zero univariate polynomial");
    let mut r = uni_trim(a.to_vec());
    if r.len() < b.len() {
        return (Vec::new(), r);
    }
    let mut q = vec![0u64; r.len() - b.len() + 1];
    let b_lc = *b.last().unwrap();
    let inv_lc = if b_lc == 1 { 1 } else { invmod(b_lc, p) };
    while r.len() >= b.len() && !r.is_empty() {
        let shift = r.len() - b.len();
        let r_lc = *r.last().unwrap();
        let scale = if inv_lc == 1 {
            r_lc
        } else {
            mulmod(r_lc, inv_lc, p)
        };
        q[shift] = scale;
        for (j, &bj) in b.iter().enumerate() {
            if bj != 0 {
                let prod = mulmod(scale, bj, p);
                r[shift + j] = submod(r[shift + j], prod, p);
            }
        }
        r = uni_trim(r);
    }
    (uni_trim(q), r)
}

fn uni_gcd(a: &[u64], b: &[u64], p: u64) -> UniPoly {
    let mut x = uni_trim(a.to_vec());
    let mut y = uni_trim(b.to_vec());
    while !y.is_empty() {
        let (_, r) = uni_divrem(&x, &y, p);
        x = y;
        y = r;
    }
    uni_monic(&x, p)
}

fn uni_powmod(base: &[u64], mut exp: u64, modulus: &[u64], p: u64) -> UniPoly {
    let mut out = vec![1u64];
    let (_, mut b) = uni_divrem(base, modulus, p);
    while exp > 0 {
        if exp & 1 == 1 {
            let prod = uni_mul(&out, &b, p);
            out = uni_divrem(&prod, modulus, p).1;
        }
        exp >>= 1;
        if exp > 0 {
            let sq = uni_mul(&b, &b, p);
            b = uni_divrem(&sq, modulus, p).1;
        }
    }
    out
}

/// Taylor shift `P(z + x0)` in `F_p[z]` via Horner accumulation.
pub fn uni_taylor_shift(coeffs: &[u64], x0: u64, p: u64) -> UniPoly {
    let mut res: UniPoly = Vec::new();
    for &c in coeffs.iter().rev() {
        if res.is_empty() {
            if c != 0 {
                res.push(c);
            }
        } else {
            let mut nxt = vec![0u64; res.len() + 1];
            for (i, &ri) in res.iter().enumerate() {
                nxt[i + 1] = ri;
                if ri != 0 && x0 != 0 {
                    let prod = mulmod(ri, x0, p);
                    nxt[i] = if nxt[i] == 0 {
                        prod
                    } else {
                        addmod(nxt[i], prod, p)
                    };
                }
            }
            if c != 0 {
                nxt[0] = if nxt[0] == 0 { c } else { addmod(nxt[0], c, p) };
            }
            res = uni_trim(nxt);
        }
    }
    res
}

/// Purely algebraic Cantor-Zassenhaus distinct `F_p`-rational root finder (zero `0..p` field scans).
pub fn cz_rational_roots(g: &[u64], p: u64) -> Vec<u64> {
    let f = uni_monic(g, p);
    if f.len() <= 1 {
        return Vec::new();
    }
    if f.len() == 2 {
        return vec![negmod(f[0], p)];
    }
    // Split out F_p-rational linear factors via gcd(f(T), T^p - T).
    let xp = uni_powmod(&[0, 1], p, &f, p);
    let rat = uni_gcd(&f, &uni_sub(&xp, &[0, 1], p), p);
    if rat.len() <= 1 {
        return Vec::new();
    }
    let mut roots = BTreeSet::new();
    fn split_rec(h_in: &[u64], p: u64, out: &mut BTreeSet<u64>) {
        let h = uni_monic(h_in, p);
        let deg = h.len().saturating_sub(1);
        if deg == 0 {
            return;
        }
        if deg == 1 {
            out.insert(negmod(h[0], p));
            return;
        }
        if deg == 2 {
            let bq = h[1];
            let cq = h[0];
            let disc = submod(mulmod(bq, bq, p), mulmod(4 % p, cq, p), p);
            if let Some(sq) = sqrt_mod_p_det(disc, p) {
                let inv2 = p.div_ceil(2);
                out.insert(mulmod(submod(sq, bq, p), inv2, p));
                out.insert(mulmod(submod(negmod(sq, p), bq, p), inv2, p));
            }
            return;
        }
        let mut seed = 1u64;
        for step in 1..4096u64 {
            seed = (seed.wrapping_mul(6364136223846793005).wrapping_add(step)) % p;
            let shift = (seed + step) % p;
            let lin = [shift, 1u64];
            let pow = uni_powmod(&lin, (p - 1) / 2, &h, p);
            let cand = uni_sub(&pow, &[1u64], p);
            let d = uni_gcd(&h, &cand, p);
            let d_deg = d.len().saturating_sub(1);
            if d_deg > 0 && d_deg < deg {
                let (q, _) = uni_divrem(&h, &d, p);
                split_rec(&d, p, out);
                split_rec(&q, p, out);
                return;
            }
        }
        panic!("Cantor-Zassenhaus split cap exceeded for deg={deg} over F_{p}");
    }
    split_rec(&rat, p, &mut roots);
    roots.into_iter().collect()
}

// ── Multivariate Polynomial Helpers over F_p[w] and F_p[w][z] ──

fn mmap_zero() -> MultiMap {
    BTreeMap::new()
}

fn mmap_const(c: u64, n_vars: usize, p: u64) -> MultiMap {
    let mut m = BTreeMap::new();
    let r = c % p;
    if r != 0 {
        m.insert(vec![0u32; n_vars], r);
    }
    m
}

fn mmap_var(idx: usize, c: u64, n_vars: usize, p: u64) -> MultiMap {
    let mut m = BTreeMap::new();
    let r = c % p;
    if r != 0 {
        let mut e = vec![0u32; n_vars];
        e[idx] = 1;
        m.insert(e, r);
    }
    m
}

fn mmap_add(a: &MultiMap, b: &MultiMap, p: u64) -> MultiMap {
    let mut out = a.clone();
    for (e, &cb) in b {
        if cb == 0 {
            continue;
        }
        match out.get_mut(e) {
            Some(ca) => {
                *ca = addmod(*ca, cb, p);
                if *ca == 0 {
                    out.remove(e);
                }
            }
            None => {
                out.insert(e.clone(), cb % p);
            }
        }
    }
    out
}

fn mmap_sub(a: &MultiMap, b: &MultiMap, p: u64) -> MultiMap {
    let mut out = a.clone();
    for (e, &cb) in b {
        if cb == 0 {
            continue;
        }
        match out.get_mut(e) {
            Some(ca) => {
                *ca = submod(*ca, cb, p);
                if *ca == 0 {
                    out.remove(e);
                }
            }
            None => {
                out.insert(e.clone(), negmod(cb, p));
            }
        }
    }
    out
}

fn mmap_scale(a: &MultiMap, s: u64, p: u64) -> MultiMap {
    let sr = s % p;
    if sr == 0 {
        return BTreeMap::new();
    }
    if sr == 1 {
        return a.clone();
    }
    let mut out = BTreeMap::new();
    for (e, &c) in a {
        let prod = mulmod(c, sr, p);
        if prod != 0 {
            out.insert(e.clone(), prod);
        }
    }
    out
}

fn mmap_mul(a: &MultiMap, b: &MultiMap, p: u64) -> MultiMap {
    if a.is_empty() || b.is_empty() {
        return BTreeMap::new();
    }
    let mut out: MultiMap = BTreeMap::new();
    for (ea, &ca) in a {
        for (eb, &cb) in b {
            let prod = mulmod(ca, cb, p);
            if prod == 0 {
                continue;
            }
            let e: Vec<u32> = ea.iter().zip(eb).map(|(&x, &y)| x + y).collect();
            match out.get_mut(&e) {
                Some(slot) => {
                    *slot = addmod(*slot, prod, p);
                    if *slot == 0 {
                        out.remove(&e);
                    }
                }
                None => {
                    out.insert(e, prod);
                }
            }
        }
    }
    out
}

fn mmap_to_f4_poly(a: &MultiMap, p: u64, ord: Ordering) -> Poly {
    let raw: Vec<(Vec<u32>, u64)> = a.iter().map(|(e, &c)| (e.clone(), c)).collect();
    normalise(&raw, p, ord)
}

fn poly_z_trim(mut v: Vec<MultiMap>) -> Vec<MultiMap> {
    while v.last().is_some_and(|m| m.is_empty()) {
        v.pop();
    }
    v
}

fn poly_z_mul(a: &[MultiMap], b: &[MultiMap], p: u64) -> Vec<MultiMap> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![mmap_zero(); a.len() + b.len() - 1];
    for (i, ai) in a.iter().enumerate() {
        if ai.is_empty() {
            continue;
        }
        for (j, bj) in b.iter().enumerate() {
            if bj.is_empty() {
                continue;
            }
            let prod = mmap_mul(ai, bj, p);
            out[i + j] = mmap_add(&out[i + j], &prod, p);
        }
    }
    poly_z_trim(out)
}

fn poly_z_sub(a: &[MultiMap], b: &[MultiMap], p: u64) -> Vec<MultiMap> {
    let n = a.len().max(b.len());
    let empty = mmap_zero();
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let ai = a.get(i).unwrap_or(&empty);
        let bi = b.get(i).unwrap_or(&empty);
        out.push(mmap_sub(ai, bi, p));
    }
    poly_z_trim(out)
}

/// Reduce `dividend(z) in F_p[w][z]` modulo monic degree-`m` `modulus(z) = z^m + sum_{j=0}^{m-1} c_j(w) z^j`.
fn poly_z_rem_monic(dividend: &[MultiMap], modulus_low: &[MultiMap], p: u64) -> Vec<MultiMap> {
    let m = modulus_low.len();
    let mut cur = dividend.to_vec();
    if cur.len() < m {
        cur.resize(m, mmap_zero());
        return cur;
    }
    for deg in (m..cur.len()).rev() {
        let lead = std::mem::take(&mut cur[deg]);
        if lead.is_empty() {
            continue;
        }
        let shift = deg - m;
        for (j, cj) in modulus_low.iter().enumerate() {
            if !cj.is_empty() {
                let prod = mmap_mul(&lead, cj, p);
                cur[shift + j] = mmap_sub(&cur[shift + j], &prod, p);
            }
        }
    }
    cur.truncate(m);
    while cur.len() < m {
        cur.push(mmap_zero());
    }
    cur
}

// ── Factor-Base Families & Riemann-Roch Principal-Divisor Padé Constructor ──

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FactorBaseFamily {
    SmallXPrincipal,
    KummerCosetPrincipal,
    DicksonT2Principal,
    CompositePolynomialPade,
}

impl FactorBaseFamily {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::SmallXPrincipal => "SmallX_Principal",
            Self::KummerCosetPrincipal => "Kummer_Coset_Principal",
            Self::DicksonT2Principal => "Dickson_T2_Principal",
            Self::CompositePolynomialPade => "Composite_Polynomial_Pade",
        }
    }
}

/// Certified principal-divisor factor base `B = {P_1, ..., P_B}` (`sum P_i = O`) with
/// Riemann-Roch Padé kernel `f_B(x, y) = A_0(x) - y B_0(x) in L(B * O)`.
#[derive(Clone, Debug)]
pub struct PrincipalPadeBase {
    pub family: FactorBaseFamily,
    pub family_detail: String,
    pub points: Vec<(u64, u64)>,
    pub index_by_x: BTreeMap<u64, usize>,
    pub a0: UniPoly,
    pub b0: UniPoly,
}

impl PrincipalPadeBase {
    pub fn len(&self) -> usize {
        self.points.len()
    }

    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    pub fn deg_a0(&self) -> usize {
        self.a0.len().saturating_sub(1)
    }

    pub fn deg_b0(&self) -> usize {
        self.b0.len().saturating_sub(1)
    }
}

/// Compute the unique 1D Riemann-Roch kernel `A_0(x) - y B_0(x) in L(B * O)` for `sum_{i=1}^B P_i = O`,
/// verifying `gcd(A_0, B_0) = 1`, vanishing on all `B` points, and the exact elliptic norm identity.
pub fn compute_rr_pade_kernel_from_principal_points(
    curve: &CertifiedOrdinaryCurveFp,
    family: FactorBaseFamily,
    family_detail: String,
    points: Vec<(u64, u64)>,
) -> PrincipalPadeBase {
    let b_size = points.len();
    assert!(b_size >= 4, "RR-Pade requires B >= 4");
    curve.assert_strict_ordinary_guardrails(b_size);
    let p = curve.p;

    let mut sum_pt: AffinePoint = None;
    let mut index_by_x = BTreeMap::new();
    for (idx, &(xi, yi)) in points.iter().enumerate() {
        assert!(curve.on_curve(Some((xi, yi))), "FB point not on curve");
        assert!(yi != 0, "2-torsion point excluded from RR-Pade base");
        assert!(
            index_by_x.insert(xi, idx).is_none(),
            "FB abscissae must be distinct"
        );
        sum_pt = curve.add(sum_pt, Some((xi, yi)));
    }
    assert!(
        sum_pt.is_none(),
        "principal-divisor base must satisfy sum_{{i=1}}^B P_i == O"
    );

    let d_a = b_size / 2;
    let d_b = (b_size - 3) / 2;
    assert_eq!((d_a + 1) + (d_b + 1), b_size);

    // Build (B - 1) x B evaluation matrix on L(B * O) = span{1..x^{d_a}, -y..-x^{d_b} y}.
    let mut mat = vec![vec![0u64; b_size]; b_size - 1];
    for (row_idx, &(xi, yi)) in points[..b_size - 1].iter().enumerate() {
        let mut xp = 1u64;
        for col in 0..=d_a {
            mat[row_idx][col] = xp;
            xp = mulmod(xp, xi, p);
        }
        let mut xp_b = 1u64;
        let neg_y = negmod(yi, p);
        for k in 0..=d_b {
            mat[row_idx][d_a + 1 + k] = mulmod(neg_y, xp_b, p);
            xp_b = mulmod(xp_b, xi, p);
        }
    }

    // Exact RREF over F_p.
    let mut piv_cols = Vec::with_capacity(b_size - 1);
    let mut r = 0usize;
    for c in 0..b_size {
        if let Some(piv) = (r..b_size - 1).find(|&i| mat[i][c] != 0) {
            mat.swap(r, piv);
            let inv_p = invmod(mat[r][c], p);
            for v in &mut mat[r] {
                if *v != 0 {
                    *v = mulmod(*v, inv_p, p);
                }
            }
            let piv_row = mat[r].clone();
            for (i, row) in mat.iter_mut().enumerate() {
                if i != r && row[c] != 0 {
                    let fac = row[c];
                    for (slot, &pv) in row.iter_mut().zip(&piv_row) {
                        if pv != 0 {
                            *slot = submod(*slot, mulmod(fac, pv, p), p);
                        }
                    }
                }
            }
            piv_cols.push(c);
            r += 1;
        }
    }
    assert_eq!(r, b_size - 1, "Riemann-Roch matrix must have rank B - 1");
    let free_col = (0..b_size)
        .find(|c| !piv_cols.contains(c))
        .expect("unique free column");
    let mut ker = vec![0u64; b_size];
    ker[free_col] = 1;
    for (i, &pc) in piv_cols.iter().enumerate() {
        ker[pc] = negmod(mat[i][free_col], p);
    }

    let a0 = uni_trim(ker[..=d_a].to_vec());
    let b0 = uni_trim(ker[d_a + 1..].to_vec());
    assert_eq!(uni_gcd(&a0, &b0, p), vec![1u64], "gcd(A_0, B_0) must be 1");

    // Verify vanishing on ALL B points (including P_B!) and exact elliptic norm factorization.
    let mut prod_x = vec![1u64];
    for &(xi, yi) in &points {
        let a_val = uni_eval(&a0, xi, p);
        let b_val = uni_eval(&b0, xi, p);
        assert_ne!(b_val, 0, "B_0(x_i) cannot vanish when gcd(A_0, B_0) == 1");
        assert_eq!(
            submod(a_val, mulmod(yi, b_val, p), p),
            0,
            "f_B failed to vanish at P_i"
        );
        prod_x = uni_mul(&prod_x, &[negmod(xi, p), 1u64], p);
    }
    let f_curve = vec![curve.b, curve.a, 0, 1];
    let norm_poly = uni_sub(
        &uni_mul(&a0, &a0, p),
        &uni_mul(&f_curve, &uni_mul(&b0, &b0, p), p),
        p,
    );
    assert_eq!(
        uni_monic(&norm_poly, p),
        prod_x,
        "Elliptic norm A_0^2 - (x^3 + a x + b) B_0^2 must equal c * prod(x - x_i)"
    );

    PrincipalPadeBase {
        family,
        family_detail,
        points,
        index_by_x,
        a0,
        b0,
    }
}

/// Close candidate abscissae stream into a `B`-point principal divisor `sum_{i=1}^B P_i = O`.
fn close_candidate_abscissae_to_principal_base(
    curve: &CertifiedOrdinaryCurveFp,
    b_size: usize,
    candidates: &[u64],
    allow_fallback_penultimate: bool,
) -> Option<Vec<(u64, u64)>> {
    let p = curve.p;
    let mut pts = Vec::with_capacity(b_size);
    let mut used_x = BTreeSet::new();
    let mut running_sum: AffinePoint = None;
    let mut cursor = 0usize;

    while pts.len() < b_size - 2 && cursor < candidates.len() {
        let x = candidates[cursor] % p;
        cursor += 1;
        if used_x.contains(&x) {
            continue;
        }
        if let Some(y) = sqrt_mod_p_det(curve.eval_rhs(x), p) {
            if y != 0 {
                pts.push((x, y));
                used_x.insert(x);
                running_sum = curve.add(running_sum, Some((x, y)));
            }
        }
    }
    if pts.len() < b_size - 2 {
        return None;
    }

    for &x_raw in &candidates[cursor..] {
        let x = x_raw % p;
        if used_x.contains(&x) {
            continue;
        }
        if let Some(y) = sqrt_mod_p_det(curve.eval_rhs(x), p) {
            if y == 0 {
                continue;
            }
            for cand_y in [y, p - y] {
                let p_bm1 = (x, cand_y);
                if let Some(sum_all) = curve.add(running_sum, Some(p_bm1)) {
                    let p_b = (sum_all.0, negmod(sum_all.1, p));
                    if p_b.1 != 0 && p_b.0 != x && !used_x.contains(&p_b.0) {
                        pts.push(p_bm1);
                        pts.push(p_b);
                        return Some(pts);
                    }
                }
            }
        }
    }

    if allow_fallback_penultimate {
        for x in 1..p {
            if used_x.contains(&x) {
                continue;
            }
            if let Some(y) = sqrt_mod_p_det(curve.eval_rhs(x), p) {
                if y == 0 {
                    continue;
                }
                for cand_y in [y, p - y] {
                    let p_bm1 = (x, cand_y);
                    if let Some(sum_all) = curve.add(running_sum, Some(p_bm1)) {
                        let p_b = (sum_all.0, negmod(sum_all.1, p));
                        if p_b.1 != 0 && p_b.0 != x && !used_x.contains(&p_b.0) {
                            pts.push(p_bm1);
                            pts.push(p_b);
                            return Some(pts);
                        }
                    }
                }
            }
        }
    }
    None
}

/// Family 1: `SmallX_Principal` — consecutive smallest abscissae closed by `P_B = -sum_{i<B} P_i`.
pub fn build_small_x_principal_base(
    curve: &CertifiedOrdinaryCurveFp,
    b_size: usize,
) -> PrincipalPadeBase {
    let xs: Vec<u64> = (1..curve.p).collect();
    let pts = close_candidate_abscissae_to_principal_base(curve, b_size, &xs, false)
        .expect("SmallX_Principal deterministic closure must succeed");
    compute_rr_pade_kernel_from_principal_points(
        curve,
        FactorBaseFamily::SmallXPrincipal,
        format!("smallest_x_closed_B{b_size}"),
        pts,
    )
}

fn multiplicative_generator_fp(p: u64) -> u64 {
    let mut n = p - 1;
    let mut primes = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            primes.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += 1;
    }
    if n > 1 {
        primes.push(n);
    }
    for g in 2..p {
        if primes.iter().all(|&q| powmod(g, (p - 1) / q, p) != 1) {
            return g;
        }
    }
    panic!("no primitive root found mod {p}");
}

/// Family 2: `Kummer_Coset_Principal` — points drawn from a minimal proper multiplicative subgroup coset `c * H`.
pub fn build_kummer_coset_principal_base(
    curve: &CertifiedOrdinaryCurveFp,
    b_size: usize,
) -> PrincipalPadeBase {
    let p = curve.p;
    let g = multiplicative_generator_fp(p);
    // Find smallest proper divisor h_ord >= 2 * b_size of p - 1 with a coset yielding >= b_size - 1 points.
    let mut divisors = Vec::new();
    for h in (b_size as u64)..(p - 1) {
        if (p - 1).is_multiple_of(h) && h <= (p - 1) / 4 {
            divisors.push(h);
            if divisors.len() >= 12 {
                break;
            }
        }
    }
    for h_ord in divisors {
        let g_h = powmod(g, (p - 1) / h_ord, p);
        let mut h_elts = Vec::with_capacity(h_ord as usize);
        let mut cur = 1u64;
        for _ in 0..h_ord {
            h_elts.push(cur);
            cur = mulmod(cur, g_h, p);
        }
        for c_pow in 0..((p - 1) / h_ord).min(32) {
            let coset_rep = powmod(g, c_pow, p);
            let coset_xs: Vec<u64> = h_elts.iter().map(|&h| mulmod(coset_rep, h, p)).collect();
            if let Some(pts) =
                close_candidate_abscissae_to_principal_base(curve, b_size, &coset_xs, false)
            {
                let in_coset = pts.iter().filter(|&&(x, _)| coset_xs.contains(&x)).count();
                return compute_rr_pade_kernel_from_principal_points(
                    curve,
                    FactorBaseFamily::KummerCosetPrincipal,
                    format!("coset_ord_{h_ord}_rep_{coset_rep}_in_coset_{in_coset}_of_{b_size}"),
                    pts,
                );
            }
        }
    }
    panic!("failed to construct Kummer_Coset_Principal base for B={b_size} on p={p}");
}

/// Evaluate Dickson polynomial `D_{2^k}(X) mod p` via `k` steps of `T -> T^2 - 2`.
pub fn eval_dickson_t2_tower(x: u64, k: u32, p: u64) -> u64 {
    let mut cur = x % p;
    for _ in 0..k {
        cur = submod(mulmod(cur, cur, p), 2 % p, p);
    }
    cur
}

/// Find a split Dickson `T_2`-tower fiber `D_{2^k}(x - s) = c_0` over `F_p` with `2^k` distinct `F_p`-roots.
pub fn find_split_dickson_t2_fiber(
    curve: &CertifiedOrdinaryCurveFp,
    k: u32,
    min_curve_lifts: usize,
) -> (u64, u64, Vec<u64>) {
    let p = curve.p;
    let deg = 1usize << k;
    let two_deg = (2 * deg) as u64;
    assert_eq!(
        (p - 1) % two_deg,
        0,
        "split F_p Dickson T_2 fiber of degree 2^{k} requires 2^{} | (p - 1)",
        k + 1
    );
    let g = multiplicative_generator_fp(p);
    // Pick alpha in F_p^* whose 2^k-th power is != +-1, and multiply by (2^k)-th roots of unity.
    let omega = powmod(g, (p - 1) / (deg as u64), p);
    let alpha = powmod(g, 1, p);
    let alpha_pow = powmod(alpha, deg as u64, p);
    assert!(alpha_pow != 1 && alpha_pow != p - 1);
    let c0 = addmod(alpha_pow, invmod(alpha_pow, p), p);

    let mut base_roots = BTreeSet::new();
    let mut om_j = 1u64;
    for _ in 0..deg {
        let u = mulmod(alpha, om_j, p);
        let root = addmod(u, invmod(u, p), p);
        assert_eq!(eval_dickson_t2_tower(root, k, p), c0);
        base_roots.insert(root);
        om_j = mulmod(om_j, omega, p);
    }
    assert_eq!(
        base_roots.len(),
        deg,
        "Dickson fiber D_{{2^{k}}}(X) = {c0} must have 2^{k} distinct F_p roots"
    );

    for shift_s in 0..p {
        let shifted: Vec<u64> = base_roots.iter().map(|&r| addmod(r, shift_s, p)).collect();
        let lifts = shifted
            .iter()
            .filter(|&&x| {
                let rhs = curve.eval_rhs(x);
                rhs != 0 && legendre_symbol(rhs, p) == 1
            })
            .count();
        if lifts >= min_curve_lifts {
            return (shift_s, c0, shifted);
        }
    }
    panic!("no shift s yielded >= {min_curve_lifts} curve lifts for Dickson D_{{2^{k}}}");
}

/// Family 3: `Dickson_T2_Principal` — points whose abscissae lie in a split Dickson `T_2`-tower fiber `D_{2^k}(x - s) = c`.
pub fn build_dickson_t2_principal_base(
    curve: &CertifiedOrdinaryCurveFp,
    b_size: usize,
) -> PrincipalPadeBase {
    // Choose smallest tower exponent k with 2^k >= 2 * b_size (so >= b_size curve lifts exist in one fiber).
    let mut k = 3u32;
    while (1usize << k) < 2 * b_size {
        k += 1;
    }
    let (shift_s, c0, fiber_xs) = find_split_dickson_t2_fiber(curve, k, b_size);
    let pts = close_candidate_abscissae_to_principal_base(curve, b_size, &fiber_xs, true)
        .expect("Dickson_T2_Principal closure must succeed");
    let in_fiber = pts
        .iter()
        .filter(|&&(x, _)| eval_dickson_t2_tower(submod(x, shift_s, curve.p), k, curve.p) == c0)
        .count();
    compute_rr_pade_kernel_from_principal_points(
        curve,
        FactorBaseFamily::DicksonT2Principal,
        format!(
            "D_{}_shift_{shift_s}_c_{c0}_in_fiber_{in_fiber}_of_{b_size}",
            1usize << k
        ),
        pts,
    )
}

/// Outcome of searching for a curve-split composite Padé pair `A_0(x) = f_hat(g(x)), B_0(x) = b_hat(g(x))`.
#[derive(Clone, Debug)]
pub struct CompositePadeSearchOutcome {
    pub b_size: usize,
    pub inner_degree: usize,
    pub candidates_tested: usize,
    pub split_hits_found: usize,
    pub chebotarev_expected_1_over_b_fact: f64,
    pub curve_split_base: Option<(PrincipalPadeBase, UniPoly, UniPoly, UniPoly)>,
    pub synthetic_tower_a0: UniPoly,
    pub synthetic_tower_b0: UniPoly,
}

fn uni_compose(outer: &[u64], inner: &[u64], p: u64) -> UniPoly {
    let mut acc: UniPoly = Vec::new();
    for &c in outer.iter().rev() {
        acc = uni_mul(&acc, inner, p);
        if c != 0 {
            acc = uni_add(&acc, &[c], p);
        }
    }
    acc
}

fn dickson_uni_poly(deg_pow2_k: u32, shift_s: u64, p: u64) -> UniPoly {
    let mut cur = vec![negmod(shift_s, p), 1u64];
    for _ in 0..deg_pow2_k {
        let sq = uni_mul(&cur, &cur, p);
        cur = uni_sub(&sq, &[2 % p], p);
    }
    cur
}

/// Family 4: `Composite_Polynomial_Pade` — searches genuine decomposable `A_0 = f_hat(g(x)), B_0 = b_hat(g(x))`
/// splitting completely into `B` distinct points on `E(F_p)`, and also builds an explicit tower-composite
/// `(A_0, B_0)` pair of exact degrees `(B/2, (B-4)/2)` to test Top-Form Regularity Invariance for all `B`.
pub fn search_composite_polynomial_pade(
    curve: &CertifiedOrdinaryCurveFp,
    b_size: usize,
    max_candidates: usize,
) -> CompositePadeSearchOutcome {
    assert!(b_size.is_multiple_of(2) && b_size >= 6);
    curve.assert_strict_ordinary_guardrails(b_size);
    let p = curve.p;
    let f_curve = vec![curve.b, curve.a, 0, 1];

    let mut b_fact = 1.0f64;
    for k in 2..=b_size {
        b_fact *= k as f64;
    }

    // Inner polynomial degree d_g >= 2 dividing B/2 when B/2 is composite, else d_g = B/2 (with linear outer A_hat).
    let half_b = b_size / 2;
    let d_g = if half_b.is_multiple_of(2) { 2 } else { half_b };
    let deg_a_hat = half_b / d_g;
    let deg_b_hat = (b_size - 4) / (2 * d_g);

    let mut tested = 0usize;
    let mut hits = 0usize;
    let mut found_base: Option<(PrincipalPadeBase, UniPoly, UniPoly, UniPoly)> = None;

    let mut rng = 0x9E37_79B9_7F4A_7C15u64 ^ ((b_size as u64) << 16) ^ p;
    let mut next_fp = || -> u64 {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        rng % p
    };

    for _ in 0..max_candidates {
        tested += 1;
        // Build monic inner polynomial g(x) of degree d_g >= 2.
        let mut g_poly = vec![0u64; d_g + 1];
        g_poly[d_g] = 1;
        for slot in g_poly.iter_mut().take(d_g) {
            *slot = next_fp();
        }
        // Build monic outer A_hat of degree deg_a_hat and B_hat of degree <= deg_b_hat.
        let mut a_hat = vec![0u64; deg_a_hat + 1];
        a_hat[deg_a_hat] = 1;
        for slot in a_hat.iter_mut().take(deg_a_hat) {
            *slot = next_fp();
        }
        let mut b_hat = vec![0u64; deg_b_hat + 1];
        for slot in b_hat.iter_mut() {
            *slot = next_fp();
        }
        b_hat = uni_trim(b_hat);
        if b_hat.is_empty() {
            b_hat.push(1);
        }

        let a0 = uni_compose(&a_hat, &g_poly, p);
        let b0 = uni_compose(&b_hat, &g_poly, p);
        if uni_gcd(&a0, &b0, p) != vec![1u64] {
            continue;
        }
        let norm_poly = uni_sub(
            &uni_mul(&a0, &a0, p),
            &uni_mul(&f_curve, &uni_mul(&b0, &b0, p), p),
            p,
        );
        if norm_poly.len() != b_size + 1 {
            continue;
        }
        // Fast F_p-splitting test: X^p - X == 0 mod norm_poly AND squarefree!
        let n_monic = uni_monic(&norm_poly, p);
        let xp = uni_powmod(&[0, 1], p, &n_monic, p);
        if xp != vec![0, 1] {
            continue;
        }
        let roots = cz_rational_roots(&n_monic, p);
        if roots.len() != b_size {
            continue;
        }
        // Every root x_i gives y_i = A_0(x_i) / B_0(x_i) on E(F_p) without square roots!
        let mut pts = Vec::with_capacity(b_size);
        let mut valid = true;
        for &xi in &roots {
            let bv = uni_eval(&b0, xi, p);
            if bv == 0 {
                valid = false;
                break;
            }
            let yv = mulmod(uni_eval(&a0, xi, p), invmod(bv, p), p);
            if yv == 0 || !curve.on_curve(Some((xi, yv))) {
                valid = false;
                break;
            }
            pts.push((xi, yv));
        }
        if !valid {
            continue;
        }
        hits += 1;
        if found_base.is_none() {
            let base = compute_rr_pade_kernel_from_principal_points(
                curve,
                FactorBaseFamily::CompositePolynomialPade,
                format!("split_composite_dg_{d_g}_B{b_size}_trial_{tested}"),
                pts,
            );
            found_base = Some((base, g_poly, a_hat, b_hat));
        }
    }

    // Build deterministic synthetic tower-composite (A_0, B_0) = (A_hat(g(x)), B_hat(g(x))) of exact
    // degrees (B/2, (B-4)/2) so F4 top-form invariance can also be measured when 1/B! blocks curve splitting.
    let g_syn = if half_b.is_multiple_of(4) {
        dickson_uni_poly(2, 3, p) // degree-4 two-level Dickson T_2(T_2(x - 3))
    } else if half_b.is_multiple_of(2) {
        dickson_uni_poly(1, 3, p) // degree-2 Dickson T_2(x - 3)
    } else {
        let mut g_odd = vec![0u64; half_b + 1];
        g_odd[0] = 5 % p;
        g_odd[1] = 2 % p;
        g_odd[half_b] = 1;
        g_odd
    };
    let dg_syn = g_syn.len() - 1;
    let da_syn = half_b / dg_syn;
    let db_syn = (b_size - 4) / (2 * dg_syn);
    let mut a_hat_syn = vec![1u64; da_syn + 1];
    a_hat_syn[0] = 2 % p;
    let mut b_hat_syn = vec![1u64; db_syn + 1];
    b_hat_syn[0] = 3 % p;
    let syn_a0 = uni_compose(&a_hat_syn, &g_syn, p);
    let syn_b0 = uni_compose(&b_hat_syn, &g_syn, p);

    CompositePadeSearchOutcome {
        b_size,
        inner_degree: d_g,
        candidates_tested: tested,
        split_hits_found: hits,
        chebotarev_expected_1_over_b_fact: 1.0 / b_fact,
        curve_split_base: found_base,
        synthetic_tower_a0: syn_a0,
        synthetic_tower_b0: syn_b0,
    }
}

// ── Deliverable 1: General Higher-Arity (m in {3, 4, 5}) RR-Padé Remainder Constructor ──

/// Constructed `RR-Padé-m` overdetermined remainder system `(R_{m-1}, ..., R_1, R_0_tilde)` in `m - 1` variables.
#[derive(Clone, Debug)]
pub struct RrPadeSystem {
    pub arity_m: usize,
    pub n_vars: usize,
    pub var_names: Vec<String>,
    pub pole_deficit_weights: Vec<u32>,
    pub v0_var_index: usize,
    pub equations: Vec<Poly>,
    pub ordinary_degrees: Vec<u32>,
    pub weighted_degrees: Vec<u32>,
    pub term_counts: Vec<usize>,
    /// Monic shifted norm coefficients `[c_0(w), ..., c_{m-1}(w)]` of `N_tilde_w(z) = z^m + sum c_j(w) z^j`.
    pub norm_low_coeffs: Vec<Poly>,
}

fn build_witness_uv_maps(
    arity_m: usize,
    y_r: u64,
    p: u64,
) -> (Vec<String>, Vec<u32>, usize, Vec<MultiMap>, Vec<MultiMap>) {
    let neg_yr = negmod(y_r, p);
    match arity_m {
        3 => {
            // w = (s, u) with pole-deficit weights (2, 1); U_w(z) = -y_R u + s z + z^2, V_w(z) = u.
            let names = vec!["s".to_string(), "u".to_string()];
            let weights = vec![2, 1];
            let n_vars = 2;
            let u_z = vec![
                mmap_var(1, neg_yr, n_vars, p),
                mmap_var(0, 1, n_vars, p),
                mmap_const(1, n_vars, p),
            ];
            let v_z = vec![mmap_var(1, 1, n_vars, p)];
            (names, weights, 1, u_z, v_z)
        }
        4 => {
            // w = (u_1, v_0, u_2) with pole-deficit weights (3, 2, 1);
            // U_w(z) = -y_R v_0 + u_1 z + u_2 z^2, V_w(z) = v_0 + z.
            let names = vec!["u1".to_string(), "v0".to_string(), "u2".to_string()];
            let weights = vec![3, 2, 1];
            let n_vars = 3;
            let u_z = vec![
                mmap_var(1, neg_yr, n_vars, p),
                mmap_var(0, 1, n_vars, p),
                mmap_var(2, 1, n_vars, p),
            ];
            let v_z = vec![mmap_var(1, 1, n_vars, p), mmap_const(1, n_vars, p)];
            (names, weights, 1, u_z, v_z)
        }
        5 => {
            // w = (u_1, v_0, u_2, v_1) with pole-deficit weights (4, 3, 2, 1);
            // U_w(z) = -y_R v_0 + u_1 z + u_2 z^2 + z^3, V_w(z) = v_0 + v_1 z.
            let names = vec![
                "u1".to_string(),
                "v0".to_string(),
                "u2".to_string(),
                "v1".to_string(),
            ];
            let weights = vec![4, 3, 2, 1];
            let n_vars = 4;
            let u_z = vec![
                mmap_var(1, neg_yr, n_vars, p),
                mmap_var(0, 1, n_vars, p),
                mmap_var(2, 1, n_vars, p),
                mmap_const(1, n_vars, p),
            ];
            let v_z = vec![mmap_var(1, 1, n_vars, p), mmap_var(3, 1, n_vars, p)];
            (names, weights, 1, u_z, v_z)
        }
        _ => panic!("RR-Pade higher-arity constructor supports m in {{3, 4, 5}}, got m={arity_m}"),
    }
}

/// Construct the `RR-Padé-m` (`m in {3, 4, 5}`) overdetermined polynomial system of `m` equations
/// in `m - 1` witness variables for arbitrary `(A_0(x), B_0(x))` and target `R = (x_R, y_R) in E(F_p)`.
pub fn build_rr_pade_system_from_polys(
    curve: &CertifiedOrdinaryCurveFp,
    a0: &[u64],
    b0: &[u64],
    target_r: (u64, u64),
    arity_m: usize,
) -> RrPadeSystem {
    let p = curve.p;
    let (x_r, y_r) = target_r;
    assert!(
        curve.on_curve(Some(target_r)),
        "target R must lie on E(F_p)"
    );
    let (var_names, weights, v0_idx, u_z, v_z) = build_witness_uv_maps(arity_m, y_r, p);
    let n_vars = var_names.len();

    // f(z + x_R) = z^3 + (3 x_R) z^2 + (3 x_R^2 + a) z + y_R^2.
    let alpha2 = mulmod(3 % p, x_r, p);
    let alpha1 = addmod(mulmod(alpha2, x_r, p), curve.a, p);
    let yr2 = mulmod(y_r, y_r, p);
    let f_shift_z = vec![
        mmap_const(yr2, n_vars, p),
        mmap_const(alpha1, n_vars, p),
        mmap_const(alpha2, n_vars, p),
        mmap_const(1, n_vars, p),
    ];

    // Compute shifted norm D_w(z) = U_w(z)^2 - f(z + x_R) V_w(z)^2; must have D_w(0) == 0 and deg_z == m + 1.
    let u_sq = poly_z_mul(&u_z, &u_z, p);
    let v_sq = poly_z_mul(&v_z, &v_z, p);
    let fv_sq = poly_z_mul(&f_shift_z, &v_sq, p);
    let diff = poly_z_sub(&u_sq, &fv_sq, p);
    assert_eq!(
        diff.len(),
        arity_m + 2,
        "U_w^2 - f V_w^2 must have exact z-degree m + 1"
    );
    assert!(
        diff[0].is_empty(),
        "vanishing at -R must cancel constant z^0 term identically"
    );
    let top_map = &diff[arity_m + 1];
    assert_eq!(top_map.len(), 1, "leading z^(m+1) coeff must be constant");
    let (top_exp, &top_coeff) = top_map.iter().next().unwrap();
    assert!(
        top_exp.iter().all(|&e| e == 0) && (top_coeff == 1 || top_coeff == p - 1),
        "leading z^(m+1) coeff must be +-1"
    );
    let inv_top = invmod(top_coeff, p);
    let norm_low_maps: Vec<MultiMap> = diff[1..=arity_m]
        .iter()
        .map(|m_j| mmap_scale(m_j, inv_top, p))
        .collect();

    // Build linear-in-w Pade determinant P_w(z) = A_0(z + x_R) V_w(z) - B_0(z + x_R) U_w(z).
    let a_sh = uni_taylor_shift(a0, x_r, p);
    let b_sh = uni_taylor_shift(b0, x_r, p);
    let a_sh_z: Vec<MultiMap> = a_sh.iter().map(|&c| mmap_const(c, n_vars, p)).collect();
    let b_sh_z: Vec<MultiMap> = b_sh.iter().map(|&c| mmap_const(c, n_vars, p)).collect();
    let av = poly_z_mul(&a_sh_z, &v_z, p);
    let bu = poly_z_mul(&b_sh_z, &u_z, p);
    let p_w_z = poly_z_sub(&av, &bu, p);

    // Reduce P_w(z) modulo monic N_tilde_w(z) -> [R_0(w), R_1(w), ..., R_{m-1}(w)].
    let mut rem_maps = poly_z_rem_monic(&p_w_z, &norm_low_maps, p);

    // Strip the exact boundary factor v_0 (or u at m=3) from R_0(w) = v_0 * R_0_tilde(w).
    let mut stripped_r0 = MultiMap::new();
    for (exp, &coeff) in &rem_maps[0] {
        assert!(
            exp[v0_idx] >= 1,
            "R_0(w) must be identically divisible by boundary variable v_0"
        );
        let mut e2 = exp.clone();
        e2[v0_idx] -= 1;
        stripped_r0.insert(e2, coeff);
    }
    rem_maps[0] = stripped_r0;

    // Order equations descending in z-power: [R_{m-1}, ..., R_1, R_0_tilde].
    let mut equations = Vec::with_capacity(arity_m);
    let mut ordinary_degrees = Vec::with_capacity(arity_m);
    let mut weighted_degrees = Vec::with_capacity(arity_m);
    let mut term_counts = Vec::with_capacity(arity_m);
    for r_map in rem_maps.iter().rev() {
        let ord_deg = r_map
            .keys()
            .map(|e| e.iter().sum::<u32>())
            .max()
            .unwrap_or(0);
        let wt_deg = r_map
            .keys()
            .map(|e| {
                e.iter()
                    .zip(&weights)
                    .map(|(&ei, &wi)| ei * wi)
                    .sum::<u32>()
            })
            .max()
            .unwrap_or(0);
        let poly = mmap_to_f4_poly(r_map, p, Ordering::Grevlex);
        term_counts.push(poly.len());
        ordinary_degrees.push(ord_deg);
        weighted_degrees.push(wt_deg);
        equations.push(poly);
    }

    let norm_low_coeffs = norm_low_maps
        .iter()
        .map(|m_j| {
            let mut raw: Vec<(Vec<u32>, u64)> = m_j.iter().map(|(e, &c)| (e.clone(), c)).collect();
            raw.sort_by(|a, b| b.0.cmp(&a.0));
            raw
        })
        .collect();

    RrPadeSystem {
        arity_m,
        n_vars,
        var_names,
        pole_deficit_weights: weights,
        v0_var_index: v0_idx,
        equations,
        ordinary_degrees,
        weighted_degrees,
        term_counts,
        norm_low_coeffs,
    }
}

/// Construct `RR-Padé-m` directly from a certified `PrincipalPadeBase`.
pub fn build_rr_pade_system(
    curve: &CertifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    target_r: (u64, u64),
    arity_m: usize,
) -> RrPadeSystem {
    curve.assert_strict_ordinary_guardrails(base.len());
    build_rr_pade_system_from_polys(curve, &base.a0, &base.b0, target_r, arity_m)
}

/// Verify birational equivalence at `m = 4` between the prompt's affine chart
/// `U(z+x_R) = -y_R + w_1 z + w_2 z^2, V(z+x_R) = 1 + w_3 z` (`w_3 != 0`) and our pole-order-5
/// monic chart `(u_1, v_0, u_2) = (w_1/w_3, 1/w_3, w_2/w_3)`.
pub fn map_m4_w123_to_pole5_chart(w1: u64, w2: u64, w3: u64, p: u64) -> (u64, u64, u64) {
    assert_ne!(
        w3 % p,
        0,
        "w_3 must be nonzero for genuine 4-summand witness"
    );
    let inv_w3 = invmod(w3, p);
    (mulmod(w1, inv_w3, p), inv_w3, mulmod(w2, inv_w3, p))
}

// ── Algebraic Zero-Dimensional Basis Solver via F4 + Cantor-Zassenhaus (Zero 0..p Scan) ──

fn extract_univariate_from_poly(g: &Poly, n_vars: usize) -> Option<(usize, UniPoly)> {
    let mut active_var: Option<usize> = None;
    let mut max_deg = 0u32;
    for (e, _) in g {
        for (i, &k) in e.iter().take(n_vars).enumerate() {
            if k > 0 {
                if let Some(prev) = active_var {
                    if prev != i {
                        return None;
                    }
                } else {
                    active_var = Some(i);
                }
                max_deg = max_deg.max(k);
            }
        }
    }
    let var_idx = active_var?;
    let mut uni = vec![0u64; (max_deg as usize) + 1];
    for (e, c) in g {
        uni[e[var_idx] as usize] = *c;
    }
    Some((var_idx, uni_trim(uni)))
}

fn specialise_poly_var(f: &Poly, var_idx: usize, val: u64, p: u64, ord: Ordering) -> Poly {
    let raw: Vec<(Vec<u32>, u64)> = f
        .iter()
        .map(|(e, c)| {
            let mut e2 = e.clone();
            let k = e2.remove(var_idx);
            let factor = if k == 0 { 1 } else { powmod(val, k as u64, p) };
            (e2, mulmod(*c, factor, p))
        })
        .collect();
    normalise(&raw, p, ord)
}

/// Extract all `F_p`-rational roots of an already computed consistent zero-dimensional Gröbner basis
/// using only F4 Lex elimination (when needed) and Cantor-Zassenhaus univariate splitting.
pub fn extract_solutions_from_zero_dim_basis_cz(
    basis: &[Poly],
    n_vars: usize,
    p: u64,
    max_degree: u32,
) -> Vec<Vec<u64>> {
    if n_vars == 0 {
        let bad = basis.iter().any(|f| f.iter().any(|(_, c)| *c % p != 0));
        return if bad { Vec::new() } else { vec![Vec::new()] };
    }
    let clean: Vec<Poly> = basis.iter().filter(|g| !g.is_empty()).cloned().collect();
    if clean
        .iter()
        .any(|g| g.len() == 1 && g[0].0.iter().all(|&e| e == 0))
    {
        return Vec::new();
    }

    // Prefer a univariate polynomial with minimal degree already present in the interreduced basis.
    let mut best_uni: Option<(usize, UniPoly)> = None;
    for g in &clean {
        if let Some((v_idx, u_poly)) = extract_univariate_from_poly(g, n_vars) {
            if best_uni
                .as_ref()
                .is_none_or(|(_, prev)| u_poly.len() < prev.len())
            {
                best_uni = Some((v_idx, u_poly));
            }
        }
    }

    // If Grevlex basis has >= 2 coupled solutions without an immediate univariate generator,
    // run Lex F4 on the tiny interreduced basis to obtain the univariate eliminant.
    let work_basis = if best_uni.is_some() {
        clean
    } else {
        let lex_rep = f4(
            &clean,
            n_vars,
            p,
            &F4Options::new(Ordering::Lex, max_degree),
        );
        if lex_rep.inconsistent {
            return Vec::new();
        }
        for g in &lex_rep.basis {
            if let Some((v_idx, u_poly)) = extract_univariate_from_poly(g, n_vars) {
                if best_uni
                    .as_ref()
                    .is_none_or(|(_, prev)| u_poly.len() < prev.len())
                {
                    best_uni = Some((v_idx, u_poly));
                }
            }
        }
        lex_rep.basis
    };

    let (var_idx, uni_poly) =
        best_uni.expect("zero-dimensional basis must admit a Lex univariate eliminant");
    let roots = cz_rational_roots(&uni_poly, p);
    let mut solutions = Vec::new();
    for r_val in roots {
        let sub_polys: Vec<Poly> = work_basis
            .iter()
            .map(|g| specialise_poly_var(g, var_idx, r_val, p, Ordering::Grevlex))
            .filter(|g| !g.is_empty())
            .collect();
        if sub_polys.is_empty() && n_vars == 1 {
            solutions.push(vec![r_val]);
            continue;
        }
        let sub_rep = f4(
            &sub_polys,
            n_vars - 1,
            p,
            &F4Options::new(Ordering::Grevlex, max_degree),
        );
        if sub_rep.inconsistent {
            continue;
        }
        for mut sub_sol in
            extract_solutions_from_zero_dim_basis_cz(&sub_rep.basis, n_vars - 1, p, max_degree)
        {
            sub_sol.insert(var_idx, r_val);
            solutions.push(sub_sol);
        }
    }
    solutions.sort();
    solutions.dedup();
    solutions
}

/// Metrics and decoded factor-base index tuples from running `RR-Padé-m` via `f4_fp::f4`.
#[derive(Clone, Debug)]
pub struct RrPadeSolveOutcome {
    pub arity_m: usize,
    pub inconsistent: bool,
    pub solving_degree: u32,
    pub solving_degree_max: u32,
    pub degree_reached: u32,
    pub max_rows: usize,
    pub max_cols: usize,
    pub max_cols_to_solution: usize,
    pub f4_field_ops: FieldOpCounts,
    pub total_solve_field_ops: FieldOpCounts,
    pub raw_witness_roots: Vec<Vec<u64>>,
    pub decompositions: Vec<Vec<usize>>,
    /// Verified lower-arity (from reducible `gcd(U_w, V_w) != 1` lifts, e.g. `m - 2` summands)
    /// or tangent-multiset factor-base relations `[(idx, mult), ...]` summing to `R` on `E(F_p)`.
    pub lower_or_multiset_relations: Vec<Vec<(usize, u32)>>,
    pub parasitic_witness_roots: usize,
}

impl FieldOpCounts {
    #[inline]
    pub fn charged_ops(&self) -> u64 {
        self.field_adds + self.field_muls
    }
}

fn eval_witness_uv_at_sol(arity_m: usize, y_r: u64, w_sol: &[u64], p: u64) -> (UniPoly, UniPoly) {
    let neg_yr = negmod(y_r, p);
    match arity_m {
        3 => (
            uni_trim(vec![mulmod(neg_yr, w_sol[1], p), w_sol[0], 1]),
            uni_trim(vec![w_sol[1]]),
        ),
        4 => (
            uni_trim(vec![mulmod(neg_yr, w_sol[1], p), w_sol[0], w_sol[2]]),
            uni_trim(vec![w_sol[1], 1]),
        ),
        5 => (
            uni_trim(vec![mulmod(neg_yr, w_sol[1], p), w_sol[0], w_sol[2], 1]),
            uni_trim(vec![w_sol[1], w_sol[3]]),
        ),
        _ => panic!("unsupported arity_m={arity_m}"),
    }
}

/// Solve `RR-Padé-m` for all distinct-summand decompositions `P_{i_1} + ... + P_{i_m} = R`
/// (`i_1 < ... < i_m`), decode any reducible lower-arity `(m - 2)`-summand / tangent-multiset
/// witness lifts, and verify zero geometric parasitic roots.
pub fn solve_rr_pade_decompositions(
    curve: &CertifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    target_r: (u64, u64),
    arity_m: usize,
) -> RrPadeSolveOutcome {
    let p = curve.p;
    let max_deg_bound = (3 * base.len() + 12) as u32;

    let (
        (
            inconsistent,
            solving_degree,
            solving_degree_max,
            degree_reached,
            max_rows,
            max_cols,
            max_cols_to_solution,
            raw_witness_roots,
            decompositions,
            lower_or_multiset,
            parasitic,
        ),
        total_counts,
    ) = with_field_op_counting(|| {
        let sys = build_rr_pade_system(curve, base, target_r, arity_m);
        let opts = F4Options::new(Ordering::Grevlex, max_deg_bound);
        let rep = f4(&sys.equations, sys.n_vars, p, &opts);
        assert!(
            !rep.timed_out && rep.pairs_above_bound == 0,
            "RR-Pade-{arity_m} F4 truncated at bound {max_deg_bound}"
        );

        let mut witness_sols = Vec::new();
        let mut found_tuples: BTreeSet<Vec<usize>> = BTreeSet::new();
        let mut found_lower: BTreeSet<Vec<(usize, u32)>> = BTreeSet::new();
        let mut parasitic_count = 0usize;

        if !rep.inconsistent {
            witness_sols =
                extract_solutions_from_zero_dim_basis_cz(&rep.basis, sys.n_vars, p, max_deg_bound);
            for w_sol in &witness_sols {
                for eq in &sys.equations {
                    assert_eq!(
                        eval(eq, w_sol, p),
                        0,
                        "witness root must satisfy all R_j == 0"
                    );
                }
                if w_sol[sys.v0_var_index] == 0 {
                    parasitic_count += 1;
                    continue;
                }
                // Evaluate monic shifted norm N_tilde_{w*}(z) = z^m + sum_{j=0}^{m-1} c_j(w*) z^j.
                let mut norm_z = vec![0u64; arity_m + 1];
                norm_z[arity_m] = 1;
                for (j, cj_poly) in sys.norm_low_coeffs.iter().enumerate() {
                    norm_z[j] = eval(cj_poly, w_sol, p);
                }
                // Strip any common vertical-line factor d(z) = gcd(U_{w*}(z), V_{w*}(z)),
                // whose square d(z)^2 divides N_tilde_{w*}(z) on lifted (m - 2*deg d)-summand hits!
                let (u_uni, v_uni) = eval_witness_uv_at_sol(arity_m, target_r.1, w_sol, p);
                if v_uni.is_empty() {
                    parasitic_count += 1;
                    continue;
                }
                let d_gcd = uni_gcd(&u_uni, &v_uni, p);
                let d_sq = uni_mul(&d_gcd, &d_gcd, p);
                let (reduced_norm, rem_norm) = uni_divrem(&norm_z, &d_sq, p);
                if !rem_norm.is_empty() || reduced_norm.len() <= 1 {
                    parasitic_count += 1;
                    continue;
                }
                let eff_m = reduced_norm.len() - 1;
                let z_roots = cz_rational_roots(&reduced_norm, p);
                let mut rem_poly = reduced_norm;
                let mut total_mult = 0usize;
                let mut mult_pairs: Vec<(usize, u32)> = Vec::with_capacity(z_roots.len());
                let mut all_in_fb = true;
                for &zr in &z_roots {
                    let lin = [negmod(zr, p), 1u64];
                    let mut mult = 0u32;
                    loop {
                        if rem_poly.len() <= 1 {
                            break;
                        }
                        let (q, r_div) = uni_divrem(&rem_poly, &lin, p);
                        if r_div.is_empty() {
                            mult += 1;
                            rem_poly = q;
                        } else {
                            break;
                        }
                    }
                    total_mult += mult as usize;
                    let xi = addmod(zr, target_r.0, p);
                    if let Some(&idx) = base.index_by_x.get(&xi) {
                        mult_pairs.push((idx, mult));
                    } else {
                        all_in_fb = false;
                        break;
                    }
                }
                if !all_in_fb || total_mult != eff_m {
                    parasitic_count += 1;
                    continue;
                }
                mult_pairs.sort_unstable_by_key(|&(idx, _)| idx);
                let mut pt_sum: AffinePoint = None;
                for &(idx, mult) in &mult_pairs {
                    for _ in 0..mult {
                        pt_sum = curve.add(pt_sum, Some(base.points[idx]));
                    }
                }
                if pt_sum != Some(target_r) {
                    parasitic_count += 1;
                    continue;
                }
                if eff_m == arity_m && mult_pairs.len() == arity_m {
                    found_tuples.insert(mult_pairs.into_iter().map(|(idx, _)| idx).collect());
                } else {
                    found_lower.insert(mult_pairs);
                }
            }
        }

        (
            rep.inconsistent,
            rep.solving_degree,
            rep.solving_degree_max,
            rep.degree_reached,
            rep.max_rows,
            rep.max_cols,
            rep.max_cols_to_solution,
            witness_sols,
            found_tuples.into_iter().collect::<Vec<_>>(),
            found_lower.into_iter().collect::<Vec<_>>(),
            parasitic_count,
        )
    });

    // Measure pure F4 cost isolated from polynomial assembly and root decoding for head-to-head F4 tables.
    let sys_plain = build_rr_pade_system(curve, base, target_r, arity_m);
    let (_, f4_only_counts) = with_field_op_counting(|| {
        f4(
            &sys_plain.equations,
            sys_plain.n_vars,
            p,
            &F4Options::new(Ordering::Grevlex, max_deg_bound),
        )
    });

    RrPadeSolveOutcome {
        arity_m,
        inconsistent,
        solving_degree,
        solving_degree_max,
        degree_reached,
        max_rows,
        max_cols,
        max_cols_to_solution,
        f4_field_ops: f4_only_counts,
        total_solve_field_ops: total_counts,
        raw_witness_roots,
        decompositions,
        lower_or_multiset_relations: lower_or_multiset,
        parasitic_witness_roots: parasitic,
    }
}

// ── Ordered Semaev S_4 (m = 3) and S_5 (m = 4) Exact F4 Baselines ──

/// Build `S_3(X_var, Y_var_or_const, U)` coefficients `[alpha_0, alpha_1, alpha_2]` in `F_p[vars][U]`.
fn semaev_s3_quadratic_in_u(
    x_poly: &MultiMap,
    y_poly: &MultiMap,
    n_vars: usize,
    a_curve: u64,
    b_curve: u64,
    p: u64,
) -> [MultiMap; 3] {
    let x_minus_y = mmap_sub(x_poly, y_poly, p);
    let a2 = mmap_mul(&x_minus_y, &x_minus_y, p);

    let x_plus_y = mmap_add(x_poly, y_poly, p);
    let xy = mmap_mul(x_poly, y_poly, p);
    let c_a = mmap_const(a_curve, n_vars, p);
    let xy_plus_a = mmap_add(&xy, &c_a, p);
    let t1 = mmap_mul(&x_plus_y, &xy_plus_a, p);
    let two_b = mmap_const(mulmod(2 % p, b_curve, p), n_vars, p);
    let a1 = mmap_scale(&mmap_add(&t1, &two_b, p), negmod(2 % p, p), p);

    let xy_minus_a = mmap_sub(&xy, &c_a, p);
    let sq = mmap_mul(&xy_minus_a, &xy_minus_a, p);
    let four_b_xpy = mmap_scale(&x_plus_y, mulmod(4 % p, b_curve, p), p);
    let a0 = mmap_sub(&sq, &four_b_xpy, p);

    [a0, a1, a2]
}

/// Build Ordered Semaev `S_4(x_1, x_2, x_3, x_R)` + `[g_D(x_1), g_D(x_2), g_D(x_3)]` in 3 variables.
pub fn build_ordered_semaev_s4_system(
    curve: &CertifiedOrdinaryCurveFp,
    domain_xs: &[u64],
    x_r: u64,
) -> Vec<Poly> {
    let p = curve.p;
    let n_vars = 3;
    let x1 = mmap_var(0, 1, n_vars, p);
    let x2 = mmap_var(1, 1, n_vars, p);
    let x3 = mmap_var(2, 1, n_vars, p);
    let xr = mmap_const(x_r, n_vars, p);

    let [c, b, a] = semaev_s3_quadratic_in_u(&x1, &x2, n_vars, curve.a, curve.b, p);
    let [l, e, dp] = semaev_s3_quadratic_in_u(&x3, &xr, n_vars, curve.a, curve.b, p);

    // Res_U(a U^2 + b U + c, dp U^2 + e U + l) = (a l - dp c)^2 - (a e - dp b)(b l - e c).
    let al_dc = mmap_sub(&mmap_mul(&a, &l, p), &mmap_mul(&dp, &c, p), p);
    let ae_db = mmap_sub(&mmap_mul(&a, &e, p), &mmap_mul(&dp, &b, p), p);
    let bl_ec = mmap_sub(&mmap_mul(&b, &l, p), &mmap_mul(&e, &c, p), p);
    let s4_map = mmap_sub(
        &mmap_mul(&al_dc, &al_dc, p),
        &mmap_mul(&ae_db, &bl_ec, p),
        p,
    );

    let mut g_uni = vec![1u64];
    for &d in domain_xs {
        g_uni = uni_mul(&g_uni, &[negmod(d, p), 1u64], p);
    }

    let mut sys = Vec::with_capacity(4);
    for v_idx in 0..3 {
        let mut raw = Vec::new();
        for (k, &coeff) in g_uni.iter().enumerate() {
            if coeff != 0 {
                let mut exp = vec![0u32; n_vars];
                exp[v_idx] = k as u32;
                raw.push((exp, coeff));
            }
        }
        sys.push(normalise(&raw, p, Ordering::Grevlex));
    }
    sys.push(mmap_to_f4_poly(&s4_map, p, Ordering::Grevlex));
    sys
}

/// Exact multivariate polynomial division by `(x_4 - x_R)^3` along variable index `3` (`x_4`).
fn divide_mmap_by_linear_x4_power(
    poly: &MultiMap,
    x_r: u64,
    power: usize,
    n_vars: usize,
    p: u64,
) -> MultiMap {
    let mut cur = poly.clone();
    for _ in 0..power {
        // Group terms by (e_0, e_1, e_2) into univariate polynomials in x_4 and divide exactly by (x_4 - x_R).
        let mut by_prefix: BTreeMap<Vec<u32>, Vec<(u32, u64)>> = BTreeMap::new();
        for (e, &c) in &cur {
            by_prefix
                .entry(vec![e[0], e[1], e[2]])
                .or_default()
                .push((e[3], c));
        }
        let lin = [negmod(x_r, p), 1u64];
        let mut next_map = MultiMap::new();
        for (pref, terms) in by_prefix {
            let max_d = terms.iter().map(|&(d, _)| d).max().unwrap_or(0) as usize;
            let mut u = vec![0u64; max_d + 1];
            for (d, c) in terms {
                u[d as usize] = c;
            }
            let (q, rem) = uni_divrem(&u, &lin, p);
            assert!(
                rem.is_empty(),
                "pseudo-resultant must be identically divisible by beta_2 = (x_4 - x_R)^2"
            );
            for (k, &qc) in q.iter().enumerate() {
                if qc != 0 {
                    let mut full_e = Vec::with_capacity(n_vars);
                    full_e.extend_from_slice(&pref);
                    full_e.push(k as u32);
                    next_map.insert(full_e, qc);
                }
            }
        }
        cur = next_map;
    }
    cur
}

/// Build Ordered Semaev `S_5(x_1, x_2, x_3, x_4, x_R)` (degree 32, top term `(x_1 x_2 x_3 x_4)^8`)
/// + `[g_D(x_1), g_D(x_2), g_D(x_3), g_D(x_4)]` in 4 variables via exact pseudo-division resultant!
pub fn build_ordered_semaev_s5_system(
    curve: &CertifiedOrdinaryCurveFp,
    domain_xs: &[u64],
    x_r: u64,
) -> Vec<Poly> {
    let p = curve.p;
    // First compute S_4(x_1, x_2, x_3, W) in 4 variables (x_1, x_2, x_3, W), then extract W^0..W^4 coeffs.
    let x1_w = mmap_var(0, 1, 4, p);
    let x2_w = mmap_var(1, 1, 4, p);
    let x3_w = mmap_var(2, 1, 4, p);
    let w_var = mmap_var(3, 1, 4, p);

    let [c, b, a] = semaev_s3_quadratic_in_u(&x1_w, &x2_w, 4, curve.a, curve.b, p);
    let [l, e, dp] = semaev_s3_quadratic_in_u(&x3_w, &w_var, 4, curve.a, curve.b, p);
    let al_dc = mmap_sub(&mmap_mul(&a, &l, p), &mmap_mul(&dp, &c, p), p);
    let ae_db = mmap_sub(&mmap_mul(&a, &e, p), &mmap_mul(&dp, &b, p), p);
    let bl_ec = mmap_sub(&mmap_mul(&b, &l, p), &mmap_mul(&e, &c, p), p);
    let s4_w_map = mmap_sub(
        &mmap_mul(&al_dc, &al_dc, p),
        &mmap_mul(&ae_db, &bl_ec, p),
        p,
    );

    // Partition s4_w_map into H(W) = sum_{k=0}^4 C_k(x_1, x_2, x_3) W^k embedded in 4-var ring (x_1, x_2, x_3, x_4).
    let mut c_w: Vec<MultiMap> = vec![mmap_zero(); 5];
    for (exp, &coeff) in &s4_w_map {
        let deg_w = exp[3] as usize;
        assert!(deg_w <= 4);
        c_w[deg_w].insert(vec![exp[0], exp[1], exp[2], 0], coeff);
    }

    // Build Q(W) = S_3(x_4, x_R, W) = beta_2(x_4) W^2 + beta_1(x_4) W + beta_0(x_4).
    let x4 = mmap_var(3, 1, 4, p);
    let xr = mmap_const(x_r, 4, p);
    let [beta0, beta1, beta2] = semaev_s3_quadratic_in_u(&x4, &xr, 4, curve.a, curve.b, p);

    // Pseudo-division of quartic H(W) by quadratic Q(W):
    // Step 1: C3' = beta2 * C3 - beta1 * C4; C2' = beta2 * C2 - beta0 * C4.
    let c3_p = mmap_sub(
        &mmap_mul(&beta2, &c_w[3], p),
        &mmap_mul(&beta1, &c_w[4], p),
        p,
    );
    let c2_p = mmap_sub(
        &mmap_mul(&beta2, &c_w[2], p),
        &mmap_mul(&beta0, &c_w[4], p),
        p,
    );
    let c1_p = mmap_mul(&beta2, &c_w[1], p);
    let c0_p = mmap_mul(&beta2, &c_w[0], p);

    // Step 2: C2'' = beta2 * C2' - beta1 * C3'; C1'' = beta2 * C1' - beta0 * C3'; C0'' = beta2 * C0'.
    let c2_pp = mmap_sub(&mmap_mul(&beta2, &c2_p, p), &mmap_mul(&beta1, &c3_p, p), p);
    let c1_pp = mmap_sub(&mmap_mul(&beta2, &c1_p, p), &mmap_mul(&beta0, &c3_p, p), p);
    let c0_pp = mmap_mul(&beta2, &c0_p, p);

    // Step 3: r1 = beta2 * C1'' - beta1 * C2''; r0 = beta2 * C0'' - beta0 * C2''.
    let r1 = mmap_sub(
        &mmap_mul(&beta2, &c1_pp, p),
        &mmap_mul(&beta1, &c2_pp, p),
        p,
    );
    let r0 = mmap_sub(
        &mmap_mul(&beta2, &c0_pp, p),
        &mmap_mul(&beta0, &c2_pp, p),
        p,
    );

    // Identity: beta_2^3 * Res_W(H, Q) = beta_0 * r_1^2 - beta_1 * r_1 * r_0 + beta_2 * r_0^2,
    // where beta_2 = (x_4 - x_R)^2, so beta_2^3 = (x_4 - x_R)^6.
    let t_a = mmap_mul(&beta0, &mmap_mul(&r1, &r1, p), p);
    let t_b = mmap_mul(&beta1, &mmap_mul(&r1, &r0, p), p);
    let t_c = mmap_mul(&beta2, &mmap_mul(&r0, &r0, p), p);
    let pseudo_res = mmap_add(&mmap_sub(&t_a, &t_b, p), &t_c, p);
    let s5_map = divide_mmap_by_linear_x4_power(&pseudo_res, x_r, 6, 4, p);

    let mut g_uni = vec![1u64];
    for &d in domain_xs {
        g_uni = uni_mul(&g_uni, &[negmod(d, p), 1u64], p);
    }

    let mut sys = Vec::with_capacity(5);
    for v_idx in 0..4 {
        let mut raw = Vec::new();
        for (k, &coeff) in g_uni.iter().enumerate() {
            if coeff != 0 {
                let mut exp = vec![0u32; 4];
                exp[v_idx] = k as u32;
                raw.push((exp, coeff));
            }
        }
        sys.push(normalise(&raw, p, Ordering::Grevlex));
    }
    sys.push(mmap_to_f4_poly(&s5_map, p, Ordering::Grevlex));
    sys
}

// ── Family 5: Coupled Quotient-Algebra Tower Norm System (`Coupled_Tower_Norm_System`) ──

/// Purely quadratic `O(log B)`-depth coupled Dickson `T_2`-tower system in `F_p[w][z] / (N_tilde_w(z))`:
/// introduces norm-coefficient aliases `gamma_j = c_j(w)` and intermediate quotient-algebra variables
/// `Xi_l(z)` (`dim_z = m`) and `Q_l(z)` (`dim_z = m - 1`) enforcing `Xi_l(z)^2 - 2 - Xi_{l+1}(z) = Q_l(z) N_tilde_w(z)`.
#[derive(Clone, Debug)]
pub struct CoupledTowerSystem {
    pub arity_m: usize,
    pub tower_k: u32,
    pub fiber_degree: usize,
    pub shift_s: u64,
    pub target_c0: u64,
    pub n_vars: usize,
    pub n_equations: usize,
    pub max_input_degree: u32,
    pub equations: Vec<Poly>,
}

pub fn build_coupled_dickson_tower_norm_system(
    curve: &CertifiedOrdinaryCurveFp,
    target_r: (u64, u64),
    arity_m: usize,
    tower_k: u32,
    shift_s: u64,
    target_c0: u64,
) -> CoupledTowerSystem {
    assert!(
        (arity_m == 3 || arity_m == 4) && tower_k >= 2,
        "Coupled tower probe supports m in {{3, 4}} and k >= 2"
    );
    let p = curve.p;
    let (x_r, y_r) = target_r;
    let (_, _, _, u_z_w, v_z_w) = build_witness_uv_maps(arity_m, y_r, p);
    let w_vars = arity_m - 1;

    // Count total variables:
    // - w_vars (0 .. w_vars)
    // - gamma_0 .. gamma_{m-1} (w_vars .. w_vars + m)
    // - For l = 1 .. tower_k:
    //   * if l < tower_k: Xi_l has m vars (xi_{l,0} .. xi_{l,m-1})
    //   * Q_{l-1} has m - 1 vars (q_{l-1,0} .. q_{l-1,m-2}) when deg_z(Xi_{l-1}^2) >= m!
    //     Note Xi_0(z) = (x_R - s) + z has degree 1 in z, so Xi_0(z)^2 - 2 has degree 2 < m (for m >= 3):
    //     zero reduction mod N_tilde_w(z) needed at step l = 1! Thus Xi_1(z) is an exact degree-2 constant in z!
    //     Reduction mod N_tilde_w(z) starts at l = 2 (where deg_z(Xi_1^2) = 4 >= m)!
    let mut total_vars = w_vars + arity_m;
    let mut xi_offsets = vec![None; (tower_k as usize) + 1];
    let mut q_offsets = vec![None; (tower_k as usize) + 1];
    for l in 2..=(tower_k as usize) {
        let q_len = if l == 2 {
            // Xi_1 has degree 2, so Xi_1^2 has degree 4 -> quotient degree is 4 - m (len = 5 - m).
            5 - arity_m
        } else {
            arity_m - 1
        };
        q_offsets[l] = Some((total_vars, q_len));
        total_vars += q_len;
        if l < (tower_k as usize) {
            xi_offsets[l] = Some(total_vars);
            total_vars += arity_m;
        }
    }

    // Re-embed witness polynomials U_w(z), V_w(z) into `total_vars` variables to extract c_j(w).
    let embed_w = |m_in: &MultiMap| -> MultiMap {
        let mut out = MultiMap::new();
        for (e, &c) in m_in {
            let mut full = vec![0u32; total_vars];
            full[..w_vars].copy_from_slice(e);
            out.insert(full, c);
        }
        out
    };
    let u_z: Vec<MultiMap> = u_z_w.iter().map(embed_w).collect();
    let v_z: Vec<MultiMap> = v_z_w.iter().map(embed_w).collect();

    let alpha2 = mulmod(3 % p, x_r, p);
    let alpha1 = addmod(mulmod(alpha2, x_r, p), curve.a, p);
    let yr2 = mulmod(y_r, y_r, p);
    let f_shift_z = vec![
        mmap_const(yr2, total_vars, p),
        mmap_const(alpha1, total_vars, p),
        mmap_const(alpha2, total_vars, p),
        mmap_const(1, total_vars, p),
    ];
    let diff = poly_z_sub(
        &poly_z_mul(&u_z, &u_z, p),
        &poly_z_mul(&f_shift_z, &poly_z_mul(&v_z, &v_z, p), p),
        p,
    );
    let top_coeff = *diff[arity_m + 1].values().next().unwrap();
    let inv_top = invmod(top_coeff, p);

    let mut eq_maps: Vec<MultiMap> = Vec::new();

    // 1. Quadratic norm-alias equations: gamma_j - c_j(w) = 0 (j = 0 .. m-1).
    let mut norm_gamma_z = Vec::with_capacity(arity_m + 1);
    for j in 0..arity_m {
        let cj = mmap_scale(&diff[1 + j], inv_top, p);
        let gamma_j = mmap_var(w_vars + j, 1, total_vars, p);
        eq_maps.push(mmap_sub(&gamma_j, &cj, p));
        norm_gamma_z.push(gamma_j);
    }
    norm_gamma_z.push(mmap_const(1, total_vars, p));

    // Level 1 exact constant polynomial in z: Xi_1(z) = ((x_R - s) + z)^2 - 2.
    let x0 = submod(x_r, shift_s, p);
    let mut prev_xi_z = vec![
        mmap_const(submod(mulmod(x0, x0, p), 2 % p, p), total_vars, p),
        mmap_const(addmod(x0, x0, p), total_vars, p),
        mmap_const(1, total_vars, p),
    ];

    // 2. Purely quadratic tower steps l = 2 ..= tower_k:
    //    Xi_{l-1}(z)^2 - 2 - Xi_l(z) - Q_{l-1}(z) * (z^m + sum gamma_j z^j) == 0.
    for l in 2..=(tower_k as usize) {
        let (q_off, q_len) = q_offsets[l].unwrap();
        let q_z: Vec<MultiMap> = (0..q_len)
            .map(|r| mmap_var(q_off + r, 1, total_vars, p))
            .collect();
        let next_xi_z: Vec<MultiMap> = if l < (tower_k as usize) {
            let xi_off = xi_offsets[l].unwrap();
            (0..arity_m)
                .map(|j| mmap_var(xi_off + j, 1, total_vars, p))
                .collect()
        } else {
            vec![mmap_const(target_c0, total_vars, p)]
        };

        let mut lhs = poly_z_mul(&prev_xi_z, &prev_xi_z, p);
        if lhs.is_empty() {
            lhs.push(mmap_zero());
        }
        lhs[0] = mmap_sub(&lhs[0], &mmap_const(2 % p, total_vars, p), p);
        lhs = poly_z_sub(&lhs, &next_xi_z, p);
        let qn = poly_z_mul(&q_z, &norm_gamma_z, p);
        let step_poly_z = poly_z_sub(&lhs, &qn, p);
        for coeff_map in step_poly_z {
            if !coeff_map.is_empty() {
                eq_maps.push(coeff_map);
            }
        }
        prev_xi_z = next_xi_z;
    }

    let max_input_deg = eq_maps
        .iter()
        .flat_map(|m_eq| m_eq.keys().map(|e| e.iter().sum::<u32>()))
        .max()
        .unwrap_or(0);
    let equations: Vec<Poly> = eq_maps
        .iter()
        .map(|m_eq| mmap_to_f4_poly(m_eq, p, Ordering::Grevlex))
        .filter(|g| !g.is_empty())
        .collect();

    CoupledTowerSystem {
        arity_m,
        tower_k,
        fiber_degree: 1usize << tower_k,
        shift_s,
        target_c0,
        n_vars: total_vars,
        n_equations: equations.len(),
        max_input_degree: max_input_deg,
        equations,
    }
}

// ── Stage 3: Pure-IC Sparse Linear Algebra mod n & End-to-End Cold `m = 4` ECDLP Solver ──

/// Sparse linear relation `sum_{(col, coeff)} coeff * var[col] == rhs (mod n)`.
#[derive(Clone, Debug)]
pub struct ModNLinearRow {
    pub terms: Vec<(usize, u64)>,
    pub rhs: u64,
}

#[inline]
fn mod_n_add(a: u64, b: u64, n: u64) -> u64 {
    ((a as u128 + b as u128) % (n as u128)) as u64
}

#[inline]
fn mod_n_sub(a: u64, b: u64, n: u64) -> u64 {
    ((a as u128 + n as u128 - (b % n) as u128) % (n as u128)) as u64
}

#[inline]
fn mod_n_mul(a: u64, b: u64, n: u64) -> u64 {
    ((a as u128 * b as u128) % (n as u128)) as u64
}

fn mod_n_inv(a: u64, n: u64) -> u64 {
    let mut r = 1u64;
    let mut base = a % n;
    let mut e = n - 2;
    while e > 0 {
        if e & 1 == 1 {
            r = mod_n_mul(r, base, n);
        }
        e >>= 1;
        if e > 0 {
            base = mod_n_mul(base, base, n);
        }
    }
    r
}

/// Solve a sparse linear system over `Z/nZ` (`n` prime) with exact operation accounting,
/// returning `(solution_vec, mod_n_arith_ops)` once full column rank `num_cols` is reached.
pub fn solve_sparse_linear_system_mod_n(
    rows: &[ModNLinearRow],
    num_cols: usize,
    n: u64,
) -> Option<(Vec<u64>, u64)> {
    assert!(is_prime_u64(n));
    let mut ops = 0u64;
    let mut pivots: BTreeMap<usize, (BTreeMap<usize, u64>, u64)> = BTreeMap::new();

    for row in rows {
        let mut cur = BTreeMap::new();
        for &(col, val) in &row.terms {
            let v = val % n;
            if v != 0 {
                let entry = cur.entry(col).or_insert(0u64);
                *entry = mod_n_add(*entry, v, n);
                ops += 1;
                if *entry == 0 {
                    cur.remove(&col);
                }
            }
        }
        let mut cur_rhs = row.rhs % n;

        while let Some(&lead_col) = cur.keys().next() {
            if let Some((piv_row, piv_rhs)) = pivots.get(&lead_col) {
                let factor = cur.remove(&lead_col).unwrap();
                for (&c, &pv) in piv_row {
                    if c == lead_col {
                        continue;
                    }
                    let prod = mod_n_mul(factor, pv, n);
                    let updated = mod_n_sub(cur.get(&c).copied().unwrap_or(0), prod, n);
                    ops += 2;
                    if updated == 0 {
                        cur.remove(&c);
                    } else {
                        cur.insert(c, updated);
                    }
                }
                cur_rhs = mod_n_sub(cur_rhs, mod_n_mul(factor, *piv_rhs, n), n);
                ops += 2;
            } else {
                let lead_val = *cur.get(&lead_col).unwrap();
                let inv_lead = mod_n_inv(lead_val, n);
                ops += 2 * (64 - n.leading_zeros() as u64);
                for val in cur.values_mut() {
                    *val = mod_n_mul(*val, inv_lead, n);
                    ops += 1;
                }
                cur_rhs = mod_n_mul(cur_rhs, inv_lead, n);
                ops += 1;
                pivots.insert(lead_col, (cur, cur_rhs));
                break;
            }
        }
        if pivots.len() == num_cols {
            break;
        }
    }

    if pivots.len() < num_cols {
        return None;
    }

    // Back-substitution in reverse pivot column order.
    let mut sol = vec![0u64; num_cols];
    for (&col, (piv_row, piv_rhs)) in pivots.iter().rev() {
        let mut val = *piv_rhs;
        for (&c2, &coeff) in piv_row {
            if c2 > col {
                val = mod_n_sub(val, mod_n_mul(coeff, sol[c2], n), n);
                ops += 2;
            }
        }
        sol[col] = val;
    }
    Some((sol, ops))
}

/// Full cold end-to-end Pure-IC discrete-log report using `m = 4` (`RR-Padé-4` / `S_5`) + Sparse LA mod `n`.
#[derive(Clone, Debug)]
pub struct ColdPureIcM4Report {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub j_invariant: u64,
    pub fb_size: usize,
    pub trials_executed: usize,
    pub relations_collected: usize,
    pub decomposition_fp_ops: u64,
    pub sparse_la_zn_ops: u64,
    pub recovered_dlog: u64,
    pub verified_xg_eq_q: bool,
}

/// Execute a 100% cold end-to-end Pure-IC ECDLP solve (`[x]G == Q`) using `m = 4` (`RR-Padé-4`)
/// algebraic relation collection + free Abel-Jacobi principal-divisor row + sparse LA over `Z/nZ`.
pub fn cold_pure_ic_ecdlp_rr_pade_m4(
    curve: &CertifiedOrdinaryCurveFp,
    fb_size: usize,
    generator_g: (u64, u64),
    target_q: (u64, u64),
    max_trials: usize,
) -> Result<ColdPureIcM4Report, String> {
    curve.assert_strict_ordinary_guardrails(fb_size);
    assert!(
        curve.on_curve(Some(generator_g)) && curve.on_curve(Some(target_q)),
        "G and Q must lie on E(F_p)"
    );
    let n = curve.n;
    let base = build_small_x_principal_base(curve, fb_size);

    // Unknowns: cols 0..fb_size are l_i = log_G(P_i), col fb_size is x = log_G(Q).
    let num_cols = fb_size + 1;
    let mut rows: Vec<ModNLinearRow> = Vec::new();

    // Free exact algebraic principal-divisor relation: sum_{i=0}^{B-1} log_G(P_i) == 0 (mod n).
    rows.push(ModNLinearRow {
        terms: (0..fb_size).map(|i| (i, 1u64)).collect(),
        rhs: 0,
    });

    let mut decomp_fp_ops = 0u64;
    let mut trials = 0usize;
    let mut state = 0xD1B5_4A32_D192_ED03u64 ^ curve.p ^ (fb_size as u64);

    while trials < max_trials {
        trials += 1;
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let u_t = 1 + (state % (n - 1));
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let v_t = 1 + (state % (n - 1));

        let r_pt = match curve.add(
            curve.mul(Some(generator_g), u_t),
            curve.mul(Some(target_q), v_t),
        ) {
            Some(pt) if pt.1 != 0 && !base.index_by_x.contains_key(&pt.0) => pt,
            _ => continue,
        };

        // Test +R_t and -R_t via m = 4 RR-Padé-4 (4 equations in 3 witness variables!).
        for (sign_eps, target_branch) in [(1i32, r_pt), (-1i32, (r_pt.0, negmod(r_pt.1, curve.p)))]
        {
            let out = solve_rr_pade_decompositions(curve, &base, target_branch, 4);
            decomp_fp_ops += out.total_solve_field_ops.charged_ops();
            assert_eq!(
                out.parasitic_witness_roots, 0,
                "RR-Pade-4 must have zero parasitic roots on valid branch targets"
            );
            for tuple in out.decompositions {
                // sign_eps * (l_{i1} + l_{i2} + l_{i3} + l_{i4}) - v_t * x == u_t (mod n).
                let coeff_fb = if sign_eps == 1 { 1 } else { n - 1 };
                let mut terms: Vec<(usize, u64)> =
                    tuple.into_iter().map(|idx| (idx, coeff_fb)).collect();
                terms.push((fb_size, mod_n_sub(0, v_t, n)));
                rows.push(ModNLinearRow { terms, rhs: u_t });
            }
            for mult_rel in out.lower_or_multiset_relations {
                let mut terms: Vec<(usize, u64)> = mult_rel
                    .into_iter()
                    .map(|(idx, mult)| {
                        let c = (mult as u64) % n;
                        let signed_c = if sign_eps == 1 { c } else { mod_n_sub(0, c, n) };
                        (idx, signed_c)
                    })
                    .collect();
                terms.push((fb_size, mod_n_sub(0, v_t, n)));
                rows.push(ModNLinearRow { terms, rhs: u_t });
            }
        }

        if rows.len() >= num_cols + 2 {
            if let Some((sol, la_ops)) = solve_sparse_linear_system_mod_n(&rows, num_cols, n) {
                let x_rec = sol[fb_size] % n;
                // Verify all FB logs and [x_rec] G == Q on-curve!
                for (i, &pt_i) in base.points.iter().enumerate() {
                    if curve.mul(Some(generator_g), sol[i]) != Some(pt_i) {
                        return Err(format!("FB discrete log mismatch at index {i}"));
                    }
                }
                let verified = curve.mul(Some(generator_g), x_rec) == Some(target_q);
                if !verified {
                    return Err("recovered discrete log failed [x]G == Q verification".to_string());
                }
                return Ok(ColdPureIcM4Report {
                    p: curve.p,
                    a: curve.a,
                    b: curve.b,
                    n,
                    j_invariant: curve.j_invariant,
                    fb_size,
                    trials_executed: trials,
                    relations_collected: rows.len(),
                    decomposition_fp_ops: decomp_fp_ops,
                    sparse_la_zn_ops: la_ops,
                    recovered_dlog: x_rec,
                    verified_xg_eq_q: verified,
                });
            }
        }
    }

    Err(format!(
        "insufficient m=4 relations ({}) after {trials} trials",
        rows.len()
    ))
}

// ── Deliverable 2 & 3: Comprehensive Systematic Benchmark Suite & Deterministic JSON Export ──

#[derive(Clone, Debug)]
pub struct HeadToHeadF4Row {
    pub arity_m: usize,
    pub b_size: usize,
    pub is_sat: bool,
    pub rr_pade_vars: usize,
    pub rr_pade_ord_degs: Vec<u32>,
    pub rr_pade_wt_degs: Vec<u32>,
    pub rr_pade_terms: Vec<usize>,
    pub rr_pade_d_reg: u32,
    pub rr_pade_max_cols: usize,
    pub rr_pade_f4_ops: u64,
    pub ordered_semaev_vars: usize,
    pub ordered_semaev_analytical_d_reg: u32,
    pub ordered_semaev_measured_d_reg: Option<u32>,
    pub ordered_semaev_max_cols: Option<usize>,
    pub ordered_semaev_f4_ops: Option<u64>,
    pub f4_op_speedup_vs_ordered: Option<f64>,
}

#[derive(Clone, Debug)]
pub struct FamilyInvarianceRow {
    pub family: String,
    pub detail: String,
    pub b_size: usize,
    pub arity_m: usize,
    pub deg_a0: usize,
    pub deg_b0: usize,
    pub ord_degs: Vec<u32>,
    pub wt_degs: Vec<u32>,
    pub max_terms: usize,
    pub unsat_d_reg: u32,
    pub unsat_max_cols: usize,
    pub unsat_f4_ops: u64,
    pub sat_d_reg: u32,
    pub sat_max_cols: usize,
    pub sat_f4_ops: u64,
}

#[derive(Clone, Debug)]
pub struct CoupledTowerProbeRow {
    pub arity_m: usize,
    pub tower_k: u32,
    pub fiber_degree_b: usize,
    pub is_sat: bool,
    pub coupled_n_vars: usize,
    pub coupled_n_eqs: usize,
    pub coupled_input_deg: u32,
    pub coupled_d_reg: u32,
    pub coupled_max_cols: usize,
    pub coupled_f4_ops: u64,
    pub direct_rr_pade_vars: usize,
    pub direct_rr_pade_d_reg: u32,
    pub direct_rr_pade_max_cols: usize,
    pub direct_rr_pade_f4_ops: u64,
}

#[derive(Clone, Debug)]
pub struct Track3ProbeSummary {
    pub benchmark_curve: CertifiedOrdinaryCurveFp,
    pub head_to_head_rows: Vec<HeadToHeadF4Row>,
    pub family_invariance_rows: Vec<FamilyInvarianceRow>,
    pub composite_search_rows: Vec<CompositePadeSearchOutcome>,
    pub coupled_tower_rows: Vec<CoupledTowerProbeRow>,
    pub m5_spot_check: (Vec<u32>, Vec<u32>, u32, usize, u64),
    pub cold_pure_ic_solves: Vec<ColdPureIcM4Report>,
}

fn pick_unsat_and_planted_sat_targets(
    curve: &CertifiedOrdinaryCurveFp,
    points: &[(u64, u64)],
    arity_m: usize,
) -> ((u64, u64), (u64, u64)) {
    // Planted SAT target: sum of first `arity_m` distinct points in the factor base.
    let mut sat_pt: AffinePoint = None;
    for &(x, y) in points.iter().take(arity_m) {
        sat_pt = curve.add(sat_pt, Some((x, y)));
    }
    let sat_r = sat_pt.expect("planted sum must be finite");

    // Deterministic UNSAT target outside all m-subsets of `points` (verified by RR-Pade or non-root check).
    let fb_xs: BTreeSet<u64> = points.iter().map(|&(x, _)| x).collect();
    // Build set of all m-subset sums (small B <= 16 -> at most C(16,4) = 1820 subsets, purely for test fixture selection).
    let mut subset_sums = BTreeSet::new();
    fn enum_sums(
        curve: &CertifiedOrdinaryCurveFp,
        pts: &[(u64, u64)],
        start: usize,
        rem: usize,
        acc: AffinePoint,
        out: &mut BTreeSet<(u64, u64)>,
    ) {
        if rem == 0 {
            if let Some(pt) = acc {
                out.insert(pt);
                out.insert((pt.0, negmod(pt.1, curve.p)));
            }
            return;
        }
        for i in start..=pts.len().saturating_sub(rem) {
            enum_sums(
                curve,
                pts,
                i + 1,
                rem - 1,
                curve.add(acc, Some(pts[i])),
                out,
            );
        }
    }
    enum_sums(curve, points, 0, arity_m, None, &mut subset_sums);

    let mut unsat_r = None;
    for x in 2..curve.p {
        if fb_xs.contains(&x) || x == sat_r.0 {
            continue;
        }
        if let Some(y) = sqrt_mod_p_det(curve.eval_rhs(x), curve.p) {
            if y != 0 && !subset_sums.contains(&(x, y)) && !subset_sums.contains(&(x, curve.p - y))
            {
                unsat_r = Some((x, y));
                break;
            }
        }
    }
    (
        unsat_r.expect("must find deterministic UNSAT target"),
        sat_r,
    )
}

/// Run the full Track-3 mathematical & empirical probe deterministically.
pub fn run_track3_logdepth_probe() -> Track3ProbeSummary {
    let curve = certified_benchmark_curve_7681();
    let p = curve.p;
    let b_sizes = [6usize, 8, 10, 12, 16];

    let mut head_to_head_rows = Vec::new();
    let mut family_invariance_rows = Vec::new();
    let mut composite_search_rows = Vec::new();

    for &b_size in &b_sizes {
        let small_x = build_small_x_principal_base(&curve, b_size);
        let kummer = build_kummer_coset_principal_base(&curve, b_size);
        let dickson = build_dickson_t2_principal_base(&curve, b_size);
        let comp_budget = if b_size == 6 {
            2500
        } else if b_size == 8 {
            60_000
        } else {
            4000
        };
        let comp_out = search_composite_polynomial_pade(&curve, b_size, comp_budget);

        // 1. Head-to-head RR-Padé-m vs Ordered Semaev S_{m+1} F4 on SmallX_Principal at m = 3 and m = 4.
        let domain_xs: Vec<u64> = small_x.points.iter().map(|&(x, _)| x).collect();
        for &arity_m in &[3usize, 4usize] {
            let (unsat_r, sat_r) =
                pick_unsat_and_planted_sat_targets(&curve, &small_x.points, arity_m);
            for (is_sat, tgt) in [(false, unsat_r), (true, sat_r)] {
                let sys = build_rr_pade_system(&curve, &small_x, tgt, arity_m);
                let max_deg = (3 * b_size + 12) as u32;
                let (rr_rep, rr_ops) = with_field_op_counting(|| {
                    f4(
                        &sys.equations,
                        sys.n_vars,
                        p,
                        &F4Options::new(Ordering::Grevlex, max_deg),
                    )
                });
                assert_eq!(rr_rep.inconsistent, !is_sat);

                let ord_vars = arity_m;
                let analytical_d_reg = if arity_m == 3 {
                    (2 * b_size + 2) as u32
                } else {
                    (3 * b_size + 5) as u32
                };

                // Run exact Ordered Semaev F4 deterministically on tractable widths (m=3: B<=8; m=4: B==6).
                let run_ordered = (arity_m == 3 && b_size <= 8) || (arity_m == 4 && b_size <= 6);
                let (ord_d_reg, ord_cols, ord_ops, speedup) = if run_ordered {
                    let ord_sys = if arity_m == 3 {
                        build_ordered_semaev_s4_system(&curve, &domain_xs, tgt.0)
                    } else {
                        build_ordered_semaev_s5_system(&curve, &domain_xs, tgt.0)
                    };
                    let ord_bound = (4 * b_size + 8) as u32;
                    let (o_rep, o_cnt) = with_field_op_counting(|| {
                        f4(
                            &ord_sys,
                            ord_vars,
                            p,
                            &F4Options::new(Ordering::Grevlex, ord_bound),
                        )
                    });
                    assert!(!o_rep.timed_out && o_rep.pairs_above_bound == 0);
                    let o_ops = o_cnt.charged_ops();
                    let r_ops = rr_ops.charged_ops().max(1);
                    (
                        Some(o_rep.solving_degree_max),
                        Some(o_rep.max_cols),
                        Some(o_ops),
                        Some((o_ops as f64) / (r_ops as f64)),
                    )
                } else {
                    (None, None, None, None)
                };

                head_to_head_rows.push(HeadToHeadF4Row {
                    arity_m,
                    b_size,
                    is_sat,
                    rr_pade_vars: sys.n_vars,
                    rr_pade_ord_degs: sys.ordinary_degrees,
                    rr_pade_wt_degs: sys.weighted_degrees,
                    rr_pade_terms: sys.term_counts,
                    rr_pade_d_reg: rr_rep.solving_degree_max,
                    rr_pade_max_cols: rr_rep.max_cols,
                    rr_pade_f4_ops: rr_ops.charged_ops(),
                    ordered_semaev_vars: ord_vars,
                    ordered_semaev_analytical_d_reg: analytical_d_reg,
                    ordered_semaev_measured_d_reg: ord_d_reg,
                    ordered_semaev_max_cols: ord_cols,
                    ordered_semaev_f4_ops: ord_ops,
                    f4_op_speedup_vs_ordered: speedup,
                });
            }
        }

        // 2. Structured factor-base invariance sweep across all 4 Padé base families at m = 3 and m = 4.
        let mut bases_to_probe: Vec<(String, String, Option<PrincipalPadeBase>, UniPoly, UniPoly)> = vec![
            (
                small_x.family.as_str().to_string(),
                small_x.family_detail.clone(),
                Some(small_x.clone()),
                small_x.a0.clone(),
                small_x.b0.clone(),
            ),
            (
                kummer.family.as_str().to_string(),
                kummer.family_detail.clone(),
                Some(kummer.clone()),
                kummer.a0.clone(),
                kummer.b0.clone(),
            ),
            (
                dickson.family.as_str().to_string(),
                dickson.family_detail.clone(),
                Some(dickson.clone()),
                dickson.a0.clone(),
                dickson.b0.clone(),
            ),
        ];
        if let Some((ref c_base, _, _, _)) = comp_out.curve_split_base {
            bases_to_probe.push((
                "Composite_Polynomial_Pade".to_string(),
                c_base.family_detail.clone(),
                Some(c_base.clone()),
                c_base.a0.clone(),
                c_base.b0.clone(),
            ));
        } else {
            bases_to_probe.push((
                "Composite_Polynomial_Pade".to_string(),
                format!("synthetic_tower_composite_B{b_size}_0_curve_splits_in_{comp_budget}"),
                None,
                comp_out.synthetic_tower_a0.clone(),
                comp_out.synthetic_tower_b0.clone(),
            ));
        }

        for (fam_name, fam_detail, opt_base, a0_poly, b0_poly) in bases_to_probe {
            for &arity_m in &[3usize, 4usize] {
                let (unsat_r, sat_r) = if let Some(ref b_real) = opt_base {
                    pick_unsat_and_planted_sat_targets(&curve, &b_real.points, arity_m)
                } else {
                    pick_unsat_and_planted_sat_targets(&curve, &small_x.points, arity_m)
                };
                let max_deg = (3 * b_size + 12) as u32;
                let sys_u =
                    build_rr_pade_system_from_polys(&curve, &a0_poly, &b0_poly, unsat_r, arity_m);
                let (rep_u, ops_u) = with_field_op_counting(|| {
                    f4(
                        &sys_u.equations,
                        sys_u.n_vars,
                        p,
                        &F4Options::new(Ordering::Grevlex, max_deg),
                    )
                });
                let (sat_d_reg, sat_cols, sat_ops) = if opt_base.is_some() {
                    let sys_s =
                        build_rr_pade_system_from_polys(&curve, &a0_poly, &b0_poly, sat_r, arity_m);
                    let (rep_s, ops_s) = with_field_op_counting(|| {
                        f4(
                            &sys_s.equations,
                            sys_s.n_vars,
                            p,
                            &F4Options::new(Ordering::Grevlex, max_deg),
                        )
                    });
                    assert!(!rep_s.inconsistent);
                    (
                        rep_s.solving_degree_max,
                        rep_s.max_cols,
                        ops_s.charged_ops(),
                    )
                } else {
                    (
                        rep_u.solving_degree_max,
                        rep_u.max_cols,
                        ops_u.charged_ops(),
                    )
                };

                family_invariance_rows.push(FamilyInvarianceRow {
                    family: fam_name.clone(),
                    detail: fam_detail.clone(),
                    b_size,
                    arity_m,
                    deg_a0: a0_poly.len().saturating_sub(1),
                    deg_b0: b0_poly.len().saturating_sub(1),
                    ord_degs: sys_u.ordinary_degrees.clone(),
                    wt_degs: sys_u.weighted_degrees.clone(),
                    max_terms: sys_u.term_counts.iter().copied().max().unwrap_or(0),
                    unsat_d_reg: rep_u.solving_degree_max,
                    unsat_max_cols: rep_u.max_cols,
                    unsat_f4_ops: ops_u.charged_ops(),
                    sat_d_reg,
                    sat_max_cols: sat_cols,
                    sat_f4_ops: sat_ops,
                });
            }
        }

        composite_search_rows.push(comp_out);
    }

    // 3. Family 5 (`Coupled_Tower_Norm_System`) degree-vs-variable Macaulay duality probe
    //    at tower depths k in {2, 3} (m=3 and m=4) plus k = 4 at m=3.
    let mut coupled_tower_rows = Vec::new();
    for &(arity_m, tower_k) in &[(3usize, 2u32), (3, 3), (3, 4), (4, 2), (4, 3)] {
        let fiber_deg = 1usize << tower_k;
        let (shift_s, c0, fiber_xs) = find_split_dickson_t2_fiber(&curve, tower_k, arity_m.max(2));
        let mut lift_pts = Vec::new();
        for &x in &fiber_xs {
            if let Some(y) = sqrt_mod_p_det(curve.eval_rhs(x), p) {
                if y != 0 {
                    lift_pts.push((x, y));
                }
            }
        }
        assert!(lift_pts.len() >= arity_m);
        let mut sat_sum: AffinePoint = None;
        for &pt in lift_pts.iter().take(arity_m) {
            sat_sum = curve.add(sat_sum, Some(pt));
        }
        let sat_r = sat_sum.unwrap();

        // Find deterministic UNSAT target for the full signed fiber.
        let mut signed_sums = BTreeSet::new();
        fn enum_signed(
            curve: &CertifiedOrdinaryCurveFp,
            pts: &[(u64, u64)],
            start: usize,
            rem: usize,
            acc: AffinePoint,
            out: &mut BTreeSet<(u64, u64)>,
        ) {
            if rem == 0 {
                if let Some(pt) = acc {
                    out.insert(pt);
                }
                return;
            }
            for i in start..pts.len() {
                for sgn_pt in [pts[i], (pts[i].0, negmod(pts[i].1, curve.p))] {
                    enum_signed(curve, pts, i, rem - 1, curve.add(acc, Some(sgn_pt)), out);
                }
            }
        }
        enum_signed(&curve, &lift_pts, 0, arity_m, None, &mut signed_sums);
        let mut unsat_r = sat_r;
        for x in 3..p {
            if fiber_xs.contains(&x) {
                continue;
            }
            if let Some(y) = sqrt_mod_p_det(curve.eval_rhs(x), p) {
                if y != 0 && !signed_sums.contains(&(x, y)) {
                    unsat_r = (x, y);
                    break;
                }
            }
        }

        // Matched direct RR-Padé base of size max(fiber_deg, 6).
        let matched_b = fiber_deg.max(6);
        let direct_base = build_small_x_principal_base(&curve, matched_b);

        for (is_sat, tgt) in [(false, unsat_r), (true, sat_r)] {
            let coupled =
                build_coupled_dickson_tower_norm_system(&curve, tgt, arity_m, tower_k, shift_s, c0);
            let coupled_bound = 24u32;
            let (c_rep, c_ops) = with_field_op_counting(|| {
                f4(
                    &coupled.equations,
                    coupled.n_vars,
                    p,
                    &F4Options::new(Ordering::Grevlex, coupled_bound),
                )
            });
            assert!(!c_rep.timed_out && c_rep.pairs_above_bound == 0);
            assert_eq!(c_rep.inconsistent, !is_sat);

            let (d_unsat, d_sat) =
                pick_unsat_and_planted_sat_targets(&curve, &direct_base.points, arity_m);
            let d_tgt = if is_sat { d_sat } else { d_unsat };
            let direct_sys = build_rr_pade_system(&curve, &direct_base, d_tgt, arity_m);
            let (d_rep, d_ops) = with_field_op_counting(|| {
                f4(
                    &direct_sys.equations,
                    direct_sys.n_vars,
                    p,
                    &F4Options::new(Ordering::Grevlex, (3 * matched_b + 12) as u32),
                )
            });

            coupled_tower_rows.push(CoupledTowerProbeRow {
                arity_m,
                tower_k,
                fiber_degree_b: fiber_deg,
                is_sat,
                coupled_n_vars: coupled.n_vars,
                coupled_n_eqs: coupled.n_equations,
                coupled_input_deg: coupled.max_input_degree,
                coupled_d_reg: c_rep.solving_degree_max,
                coupled_max_cols: c_rep.max_cols,
                coupled_f4_ops: c_ops.charged_ops(),
                direct_rr_pade_vars: direct_sys.n_vars,
                direct_rr_pade_d_reg: d_rep.solving_degree_max,
                direct_rr_pade_max_cols: d_rep.max_cols,
                direct_rr_pade_f4_ops: d_ops.charged_ops(),
            });
        }
    }

    // 4. Optional m = 5 (`RR-Padé-5` / `S_6`: 5 equations in 4 witness variables) spot verification at B = 8.
    let base_b8 = build_small_x_principal_base(&curve, 8);
    let (_, sat_m5) = pick_unsat_and_planted_sat_targets(&curve, &base_b8.points, 5);
    let sys_m5 = build_rr_pade_system(&curve, &base_b8, sat_m5, 5);
    let out_m5 = solve_rr_pade_decompositions(&curve, &base_b8, sat_m5, 5);
    assert!(
        out_m5.decompositions.contains(&vec![0, 1, 2, 3, 4]) && out_m5.parasitic_witness_roots == 0
    );
    let m5_spot_check = (
        sys_m5.ordinary_degrees,
        sys_m5.weighted_degrees,
        out_m5.solving_degree_max,
        out_m5.max_cols,
        out_m5.f4_field_ops.charged_ops(),
    );

    // 5. Cold end-to-end Pure-IC ECDLP solves using m = 4 (`RR-Padé-4` + Sparse LA mod n).
    let curve_1031 = certified_ordinary_curve_for_prime(1031);
    let mut g_1031 = None;
    for x in 40..curve_1031.p {
        if let Some(y) = sqrt_mod_p_det(curve_1031.eval_rhs(x), curve_1031.p) {
            if y != 0 {
                g_1031 = Some((x, y));
                break;
            }
        }
    }
    let g1 = g_1031.unwrap();
    let secret_x1 = 719u64;
    let q1 = curve_1031.mul(Some(g1), secret_x1).unwrap();
    let solve_1031 =
        cold_pure_ic_ecdlp_rr_pade_m4(&curve_1031, 10, g1, q1, 400).expect("m=4 cold Pure-IC 1031");
    assert_eq!(solve_1031.recovered_dlog, secret_x1);

    let curve_2017 = certified_ordinary_curve_for_prime(2017);
    let mut g_2017 = None;
    for x in 60..curve_2017.p {
        if let Some(y) = sqrt_mod_p_det(curve_2017.eval_rhs(x), curve_2017.p) {
            if y != 0 {
                g_2017 = Some((x, y));
                break;
            }
        }
    }
    let g2 = g_2017.unwrap();
    let secret_x2 = 1387u64;
    let q2 = curve_2017.mul(Some(g2), secret_x2).unwrap();
    let solve_2017 =
        cold_pure_ic_ecdlp_rr_pade_m4(&curve_2017, 14, g2, q2, 400).expect("m=4 cold Pure-IC 2017");
    assert_eq!(solve_2017.recovered_dlog, secret_x2);

    Track3ProbeSummary {
        benchmark_curve: curve,
        head_to_head_rows,
        family_invariance_rows,
        composite_search_rows,
        coupled_tower_rows,
        m5_spot_check,
        cold_pure_ic_solves: vec![solve_1031, solve_2017],
    }
}

fn fmt_u32_slice(v: &[u32]) -> String {
    let items: Vec<String> = v.iter().map(|x| x.to_string()).collect();
    format!("[{}]", items.join(", "))
}

fn fmt_usize_slice(v: &[usize]) -> String {
    let items: Vec<String> = v.iter().map(|x| x.to_string()).collect();
    format!("[{}]", items.join(", "))
}

fn fmt_opt_u32(v: Option<u32>) -> String {
    v.map_or_else(|| "null".to_string(), |x| x.to_string())
}

fn fmt_opt_usize(v: Option<usize>) -> String {
    v.map_or_else(|| "null".to_string(), |x| x.to_string())
}

fn fmt_opt_u64(v: Option<u64>) -> String {
    v.map_or_else(|| "null".to_string(), |x| x.to_string())
}

fn fmt_opt_f64(v: Option<f64>) -> String {
    v.map_or_else(|| "null".to_string(), |x| format!("{x:.2}"))
}

/// Format `Track3ProbeSummary` deterministically as compact pretty JSON (`< 50 KiB`) using pure `std`.
pub fn format_track3_summary_json(s: &Track3ProbeSummary) -> String {
    let mut out = String::with_capacity(32 * 1024);
    let c = &s.benchmark_curve;
    let _ = writeln!(out, "{{");
    let _ = writeln!(
        out,
        "  \"track\": \"Track 3: Log-Depth Rational Pade Remainder m>=4 Theorist & Prober\","
    );
    let _ = writeln!(
        out,
        "  \"guardrails\": {{\"pure_ic_only\": true, \"excluded_j_invariants\": [0, 1728], \"zero_bsgs_rho_mitm\": true}},"
    );
    let _ = writeln!(
        out,
        "  \"benchmark_curve\": {{\"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"trace\": {}, \"j_invariant\": {}, \"min_checked_mov_k\": {}}},\n  \"m5_s6_spot_check_B8\": {{\"vars\": 4, \"eqs\": 5, \"ord_degs\": {}, \"wt_degs_4_3_2_1\": {}, \"d_reg\": {}, \"max_cols\": {}, \"f4_ops\": {}}},",
        c.p,
        c.a,
        c.b,
        c.n,
        c.trace,
        c.j_invariant,
        c.min_checked_embedding_degree,
        fmt_u32_slice(&s.m5_spot_check.0),
        fmt_u32_slice(&s.m5_spot_check.1),
        s.m5_spot_check.2,
        s.m5_spot_check.3,
        s.m5_spot_check.4
    );

    let _ = writeln!(out, "  \"head_to_head_rr_pade_vs_ordered_semaev\": [");
    for (idx, r) in s.head_to_head_rows.iter().enumerate() {
        let comma = if idx + 1 == s.head_to_head_rows.len() {
            ""
        } else {
            ","
        };
        let _ = writeln!(
            out,
            "    {{\"m\": {}, \"B\": {}, \"sat\": {}, \"rr_vars\": {}, \"rr_ord_degs\": {}, \"rr_wt_degs\": {}, \"rr_terms\": {}, \"rr_d_reg\": {}, \"rr_max_cols\": {}, \"rr_f4_ops\": {}, \"ord_vars\": {}, \"ord_analytical_d_reg\": {}, \"ord_measured_d_reg\": {}, \"ord_max_cols\": {}, \"ord_f4_ops\": {}, \"speedup_vs_ord_f4\": {}}}{comma}",
            r.arity_m,
            r.b_size,
            r.is_sat,
            r.rr_pade_vars,
            fmt_u32_slice(&r.rr_pade_ord_degs),
            fmt_u32_slice(&r.rr_pade_wt_degs),
            fmt_usize_slice(&r.rr_pade_terms),
            r.rr_pade_d_reg,
            r.rr_pade_max_cols,
            r.rr_pade_f4_ops,
            r.ordered_semaev_vars,
            r.ordered_semaev_analytical_d_reg,
            fmt_opt_u32(r.ordered_semaev_measured_d_reg),
            fmt_opt_usize(r.ordered_semaev_max_cols),
            fmt_opt_u64(r.ordered_semaev_f4_ops),
            fmt_opt_f64(r.f4_op_speedup_vs_ordered)
        );
    }
    let _ = writeln!(out, "  ],");

    let _ = writeln!(out, "  \"structured_family_invariance_sweep\": [");
    for (idx, r) in s.family_invariance_rows.iter().enumerate() {
        let comma = if idx + 1 == s.family_invariance_rows.len() {
            ""
        } else {
            ","
        };
        let _ = writeln!(
            out,
            "    {{\"family\": \"{}\", \"detail\": \"{}\", \"B\": {}, \"m\": {}, \"deg_a0\": {}, \"deg_b0\": {}, \"ord_degs\": {}, \"wt_degs\": {}, \"max_terms\": {}, \"unsat_d_reg\": {}, \"unsat_max_cols\": {}, \"unsat_f4_ops\": {}, \"sat_d_reg\": {}, \"sat_max_cols\": {}, \"sat_f4_ops\": {}}}{comma}",
            r.family,
            r.detail,
            r.b_size,
            r.arity_m,
            r.deg_a0,
            r.deg_b0,
            fmt_u32_slice(&r.ord_degs),
            fmt_u32_slice(&r.wt_degs),
            r.max_terms,
            r.unsat_d_reg,
            r.unsat_max_cols,
            r.unsat_f4_ops,
            r.sat_d_reg,
            r.sat_max_cols,
            r.sat_f4_ops
        );
    }
    let _ = writeln!(out, "  ],");

    let _ = writeln!(out, "  \"composite_polynomial_pade_splitting_census\": [");
    for (idx, r) in s.composite_search_rows.iter().enumerate() {
        let comma = if idx + 1 == s.composite_search_rows.len() {
            ""
        } else {
            ","
        };
        let _ = writeln!(
            out,
            "    {{\"B\": {}, \"inner_deg\": {}, \"candidates_tested\": {}, \"curve_split_hits\": {}, \"chebotarev_1_over_B_fact\": {:.3e}}}{comma}",
            r.b_size,
            r.inner_degree,
            r.candidates_tested,
            r.split_hits_found,
            r.chebotarev_expected_1_over_b_fact
        );
    }
    let _ = writeln!(out, "  ],");

    let _ = writeln!(out, "  \"coupled_tower_norm_duality_probe\": [");
    for (idx, r) in s.coupled_tower_rows.iter().enumerate() {
        let comma = if idx + 1 == s.coupled_tower_rows.len() {
            ""
        } else {
            ","
        };
        let _ = writeln!(
            out,
            "    {{\"m\": {}, \"tower_k\": {}, \"fiber_deg\": {}, \"sat\": {}, \"coupled_vars\": {}, \"coupled_eqs\": {}, \"coupled_in_deg\": {}, \"coupled_d_reg\": {}, \"coupled_max_cols\": {}, \"coupled_f4_ops\": {}, \"direct_vars\": {}, \"direct_d_reg\": {}, \"direct_max_cols\": {}, \"direct_f4_ops\": {}}}{comma}",
            r.arity_m,
            r.tower_k,
            r.fiber_degree_b,
            r.is_sat,
            r.coupled_n_vars,
            r.coupled_n_eqs,
            r.coupled_input_deg,
            r.coupled_d_reg,
            r.coupled_max_cols,
            r.coupled_f4_ops,
            r.direct_rr_pade_vars,
            r.direct_rr_pade_d_reg,
            r.direct_rr_pade_max_cols,
            r.direct_rr_pade_f4_ops
        );
    }
    let _ = writeln!(out, "  ],");

    let _ = writeln!(out, "  \"cold_pure_ic_m4_ecdlp_verifications\": [");
    for (idx, r) in s.cold_pure_ic_solves.iter().enumerate() {
        let comma = if idx + 1 == s.cold_pure_ic_solves.len() {
            ""
        } else {
            ","
        };
        let _ = writeln!(
            out,
            "    {{\"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"j\": {}, \"B\": {}, \"trials\": {}, \"relations\": {}, \"decomp_fp_ops\": {}, \"sparse_la_zn_ops\": {}, \"recovered_x\": {}, \"verified_xg_eq_q\": {}}}{comma}",
            r.p,
            r.a,
            r.b,
            r.n,
            r.j_invariant,
            r.fb_size,
            r.trials_executed,
            r.relations_collected,
            r.decomposition_fp_ops,
            r.sparse_la_zn_ops,
            r.recovered_dlog,
            r.verified_xg_eq_q
        );
    }
    let _ = writeln!(out, "  ],");

    let _ = writeln!(
        out,
        "  \"structural_laws_established\": [\n    \"Law 1 (Higher-Arity RR-Pade Collapse): In the pole-order-(m+1) affine chart with exact boundary stripping R_0 = v_0 * R_0_tilde, RR-Pade-4 reduces 4-summand S_5 decomposition to 4 equations in 3 variables of ordinary degrees (B-4, B-4, B-4, B-5) and (3,2,1)-weighted degrees <= B, with zero parasitic roots.\",\n    \"Law 2 (Top-Form Regularity Invariance & Chebotarev Wall): For every even-B principal-divisor base, A_0^2 - (x^3+ax+b)B_0^2 = c * prod(x - x_i) locks deg(A_0) = B/2 unconditionally, making the top ordinary-degree homogeneous ideal of (R_3, R_2, R_1, R_0_tilde) invariant across SmallX, Kummer_Coset, Dickson_T2, and Composite_Polynomial_Pade; meanwhile curve-split composite Pade pairs decay as 1/B! against p^(d_g + B/d_g - 1) parameters.\",\n    \"Law 3 (Coupled Quotient-Tower Degree-Variable Duality): Lifting O(log B) Dickson/composite tower steps into F_p[w][z]/(N_tilde_w(z)) drops input degrees to 2 and collapses F4 d_reg from Theta(B) to O(m log B), but expands variables to Theta(m log B), trading O(B^(m-1)) few-variable columns for 2^(Theta(m log B)) = B^(Theta(m)) many-variable Macaulay columns.\"\n  ]"
    );
    let _ = writeln!(out, "}}");
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::path::Path;

    #[test]
    fn guardrails_reject_special_j0_and_j1728_curves() {
        // j = 0: y^2 = x^3 + 7 over F_1031
        assert!(CertifiedOrdinaryCurveFp::new(1031, 0, 7).is_err());
        // j = 1728: y^2 = x^3 + 5 x over F_1031
        assert!(CertifiedOrdinaryCurveFp::new(1031, 5, 0).is_err());
    }

    #[test]
    fn rr_pade_m4_exact_soundness_completeness_and_zero_parasitic_roots() {
        let curve = certified_ordinary_curve_for_prime(1031);
        let base = build_small_x_principal_base(&curve, 10);

        // Verify ordinary degree law (B-4, B-4, B-4, B-5) = (6, 6, 6, 5) at B = 10!
        let (unsat_r, sat_r) = pick_unsat_and_planted_sat_targets(&curve, &base.points, 4);
        let sys = build_rr_pade_system(&curve, &base, sat_r, 4);
        assert_eq!(sys.ordinary_degrees, vec![6, 6, 6, 5]);
        assert!(sys.weighted_degrees[0] <= 6);
        assert!(sys.weighted_degrees[1] <= 8);
        assert!(sys.weighted_degrees[2] <= 10);
        assert!(sys.weighted_degrees[3] <= 7);

        // Verify w1,w2,w3 chart birational mapping on planted SAT solution.
        let out_sat = solve_rr_pade_decompositions(&curve, &base, sat_r, 4);
        assert_eq!(out_sat.parasitic_witness_roots, 0);
        assert!(out_sat.decompositions.contains(&vec![0, 1, 2, 3]));
        for w_sol in &out_sat.raw_witness_roots {
            let (u1, v0, u2) = (w_sol[0], w_sol[1], w_sol[2]);
            let w3 = invmod(v0, curve.p);
            let w1 = mulmod(u1, w3, curve.p);
            let w2 = mulmod(u2, w3, curve.p);
            assert_eq!(
                map_m4_w123_to_pole5_chart(w1, w2, w3, curve.p),
                (u1, v0, u2)
            );
        }

        // Verify UNSAT returns inconsistent == true and 0 decompositions.
        let out_unsat = solve_rr_pade_decompositions(&curve, &base, unsat_r, 4);
        assert!(out_unsat.inconsistent);
        assert!(out_unsat.decompositions.is_empty());
        assert_eq!(out_unsat.parasitic_witness_roots, 0);

        // Exhaustively compare RR-Padé-4 against all C(10, 4) = 210 distinct 4-subsets across 25 deterministic targets!
        let mut truth_by_target: BTreeMap<(u64, u64), BTreeSet<Vec<usize>>> = BTreeMap::new();
        for i0 in 0..10 {
            for i1 in (i0 + 1)..10 {
                let s01 = curve.add(Some(base.points[i0]), Some(base.points[i1]));
                for i2 in (i1 + 1)..10 {
                    let s012 = curve.add(s01, Some(base.points[i2]));
                    for i3 in (i2 + 1)..10 {
                        if let Some(sum_pt) = curve.add(s012, Some(base.points[i3])) {
                            truth_by_target
                                .entry(sum_pt)
                                .or_default()
                                .insert(vec![i0, i1, i2, i3]);
                        }
                    }
                }
            }
        }

        let mut checked = 0usize;
        for x in 25..curve.p {
            if base.index_by_x.contains_key(&x) {
                continue;
            }
            if let Some(y) = sqrt_mod_p_det(curve.eval_rhs(x), curve.p) {
                if y == 0 {
                    continue;
                }
                let tgt = (x, y);
                let out = solve_rr_pade_decompositions(&curve, &base, tgt, 4);
                assert_eq!(out.parasitic_witness_roots, 0);
                let expected: Vec<Vec<usize>> = truth_by_target
                    .get(&tgt)
                    .cloned()
                    .unwrap_or_default()
                    .into_iter()
                    .collect();
                assert_eq!(
                    out.decompositions, expected,
                    "RR-Pade-4 mismatch against exact distinct-4-subset truth at R={tgt:?}"
                );
                checked += 1;
                if checked >= 25 {
                    break;
                }
            }
        }
        assert_eq!(checked, 25);
    }

    #[test]
    fn ordered_semaev_s5_vanishes_on_4_summand_hits_and_non_vanishes_off_hits() {
        let curve = certified_ordinary_curve_for_prime(1031);
        let base = build_small_x_principal_base(&curve, 6);
        let domain_xs: Vec<u64> = base.points.iter().map(|&(x, _)| x).collect();
        let (unsat_r, sat_r) = pick_unsat_and_planted_sat_targets(&curve, &base.points, 4);

        let sys_sat = build_ordered_semaev_s5_system(&curve, &domain_xs, sat_r.0);
        assert_eq!(sys_sat.len(), 5);
        let s5_poly = &sys_sat[4];
        assert_eq!(
            s5_poly[0].0,
            vec![8, 8, 8, 8],
            "top monomial of S_5 must be (x1 x2 x3 x4)^8"
        );
        let planted_pt = vec![
            base.points[0].0,
            base.points[1].0,
            base.points[2].0,
            base.points[3].0,
        ];
        assert_eq!(eval(s5_poly, &planted_pt, curve.p), 0);

        let sys_unsat = build_ordered_semaev_s5_system(&curve, &domain_xs, unsat_r.0);
        assert_ne!(eval(&sys_unsat[4], &planted_pt, curve.p), 0);
    }

    #[test]
    fn track3_full_probe_and_deterministic_json_export() {
        let summary = run_track3_logdepth_probe();

        // 1. Verify RR-Padé-4 strictly beats Ordered Semaev S_5 F4 at B = 6 in d_reg, max_cols, and field ops!
        for row in &summary.head_to_head_rows {
            if row.arity_m == 4 && row.b_size == 6 {
                let ord_d = row.ordered_semaev_measured_d_reg.unwrap();
                let ord_cols = row.ordered_semaev_max_cols.unwrap();
                let ord_ops = row.ordered_semaev_f4_ops.unwrap();
                assert!(
                    row.rr_pade_d_reg < ord_d,
                    "RR-Pade-4 d_reg={} must beat Ordered S_5 d_reg={ord_d}",
                    row.rr_pade_d_reg
                );
                assert!(
                    row.rr_pade_max_cols < ord_cols,
                    "RR-Pade-4 max_cols={} must beat Ordered S_5 max_cols={ord_cols}",
                    row.rr_pade_max_cols
                );
                assert!(
                    row.rr_pade_f4_ops * 100 < ord_ops,
                    "RR-Pade-4 ops={} must beat Ordered S_5 ops={ord_ops} by >100x",
                    row.rr_pade_f4_ops
                );
            }
        }

        // 2. Verify Top-Form Regularity Invariance across all 4 Padé base families at B in {6, 8, 10, 12, 16}!
        for &b_size in &[6usize, 8, 10, 12, 16] {
            let m4_rows: Vec<&FamilyInvarianceRow> = summary
                .family_invariance_rows
                .iter()
                .filter(|r| r.b_size == b_size && r.arity_m == 4)
                .collect();
            assert_eq!(m4_rows.len(), 4);
            let ref_d_reg = m4_rows[0].unsat_d_reg;
            let ref_ord_degs = &m4_rows[0].ord_degs;
            for r in &m4_rows[1..] {
                assert_eq!(&r.ord_degs, ref_ord_degs);
                assert_eq!(
                    r.unsat_d_reg, ref_d_reg,
                    "Top-form invariance violated for {} at B={b_size}",
                    r.family
                );
            }
        }

        // 3. Verify cold Pure-IC m = 4 [x]G == Q verifications all passed.
        assert_eq!(summary.cold_pure_ic_solves.len(), 2);
        for rep in &summary.cold_pure_ic_solves {
            assert!(rep.verified_xg_eq_q);
        }

        // 4. Write deterministic JSON artifact (< 50 KiB) to owned output path.
        let json = format_track3_summary_json(&summary);
        assert!(
            json.len() < 50 * 1024,
            "JSON output size {} bytes exceeds 50 KiB cap",
            json.len()
        );
        let out_path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .unwrap()
            .join("research/rr_pade_pure_ic_20261213/track3_logdepth_results.json");
        if let Some(parent_dir) = out_path.parent() {
            fs::create_dir_all(parent_dir).expect("create research output directory");
        }
        fs::write(&out_path, &json).expect("write track3_logdepth_results.json");
    }
}
