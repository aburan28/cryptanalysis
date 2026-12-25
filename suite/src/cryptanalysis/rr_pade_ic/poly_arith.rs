//! Counted prime-field arithmetic, univariate polynomial algebra (Karatsuba + Newton
//! fast division + Euclidean/pseudo-division GCD + Taylor shift + deterministic
//! Cantor-Zassenhaus root extraction), Montgomery batch inversion, and subproduct-tree
//! fast multipoint evaluation & polynomial interpolation over `F_p[u]`.

use super::curve_gate::{legendre_u64, mod_add_u64, mod_mul_u64, mod_sub_u64};

const KARATSUBA_THRESHOLD: usize = 24;
const FAST_DIV_THRESHOLD: usize = 48;
const CZ_SHIFT_CAP: u64 = 4096;

/// Exact deterministic field-operation ledger over `F_p`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FieldOpLedger {
    /// Counted additions, subtractions, and nonzero negations.
    pub adds: u64,
    /// Total multiplications (including Fermat `a^(p-2)` exponentiation multiplications).
    pub muls: u64,
    /// Subset of `muls` performed inside `inv()` calls.
    pub inv_muls: u64,
    /// Number of field inversion calls.
    pub invs: u64,
}

impl FieldOpLedger {
    /// `s4_shared_grid_20261212` / `s4_rank_profile_20261212` convention:
    /// `adds + muls` (where `muls` includes Fermat inversion multiplications).
    #[inline]
    pub fn fermat_ops(&self) -> u64 {
        self.adds + self.muls
    }

    /// `f4_fp` / `prime_split_graph` convention: `adds + muls + invs`
    /// (Fermat multiplications plus 1 marker per inversion).
    #[inline]
    pub fn f4_charged_ops(&self) -> u64 {
        self.adds + self.muls + self.invs
    }

    /// Unit-cost inversion model: `adds + (muls - inv_muls) + invs`.
    #[inline]
    pub fn unit_inv_ops(&self) -> u64 {
        self.adds + (self.muls - self.inv_muls) + self.invs
    }

    pub fn add_assign(&mut self, other: &Self) {
        self.adds += other.adds;
        self.muls += other.muls;
        self.inv_muls += other.inv_muls;
        self.invs += other.invs;
    }
}

/// Prime field `F_p` context recording every arithmetic operation deterministically.
#[derive(Clone, Debug)]
pub struct CountedFp {
    pub p: u64,
    pub ledger: FieldOpLedger,
}

impl CountedFp {
    pub fn new(p: u64) -> Self {
        assert!(p > 3, "CountedFp requires odd prime p > 3");
        Self {
            p,
            ledger: FieldOpLedger::default(),
        }
    }

    #[inline]
    pub fn add(&mut self, a: u64, b: u64) -> u64 {
        self.ledger.adds += 1;
        mod_add_u64(a % self.p, b % self.p, self.p)
    }

    #[inline]
    pub fn sub(&mut self, a: u64, b: u64) -> u64 {
        self.ledger.adds += 1;
        mod_sub_u64(a % self.p, b % self.p, self.p)
    }

    #[inline]
    pub fn neg(&mut self, a: u64) -> u64 {
        let r = a % self.p;
        if r == 0 {
            0
        } else {
            self.ledger.adds += 1;
            self.p - r
        }
    }

    #[inline]
    pub fn mul(&mut self, a: u64, b: u64) -> u64 {
        self.ledger.muls += 1;
        mod_mul_u64(a % self.p, b % self.p, self.p)
    }

    pub fn pow(&mut self, mut base: u64, mut exp: u64) -> u64 {
        base %= self.p;
        let mut out = 1u64;
        while exp > 0 {
            if exp & 1 == 1 {
                out = self.mul(out, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.mul(base, base);
            }
        }
        out
    }

    pub fn inv(&mut self, a: u64) -> u64 {
        let base_in = a % self.p;
        assert_ne!(base_in, 0, "division by zero in CountedFp::inv");
        self.ledger.invs += 1;
        let muls_before = self.ledger.muls;
        let res = self.pow(base_in, self.p - 2);
        self.ledger.inv_muls += self.ledger.muls - muls_before;
        res
    }

    /// Counted Tonelli-Shanks square root modulo `p`, returning `min(r, p - r)`.
    pub fn sqrt_counted(&mut self, a: u64) -> Option<u64> {
        let rem = a % self.p;
        if rem == 0 {
            return Some(0);
        }
        let leg = self.pow(rem, (self.p - 1) / 2);
        if leg != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            let r = self.pow(rem, (self.p + 1) / 4);
            return Some(r.min(self.p - r));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while legendre_u64(z, self.p) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(rem, q);
        let mut r = self.pow(rem, q.div_ceil(2));
        while t != 1 {
            let mut i = 1u32;
            let mut tmp = self.mul(t, t);
            while tmp != 1 {
                tmp = self.mul(tmp, tmp);
                i += 1;
                if i >= m {
                    return None;
                }
            }
            let b = self.pow(c, 1u64 << (m - i - 1));
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r.min(self.p - r))
    }
}

/// Montgomery batch inversion of nonzero slices in `1` field inversion + `3*(k - 1)` muls.
/// Entries equal to `0` are left as `0` without failing.
pub fn batch_invert_allow_zero(vals: &[u64], f: &mut CountedFp) -> Vec<u64> {
    let mut out = vec![0u64; vals.len()];
    let mut nz_indices = Vec::with_capacity(vals.len());
    let mut prefix = Vec::with_capacity(vals.len());
    let mut acc = 1u64;
    for (i, &v) in vals.iter().enumerate() {
        let vr = v % f.p;
        if vr != 0 {
            nz_indices.push(i);
            prefix.push(acc);
            acc = if acc == 1 { vr } else { f.mul(acc, vr) };
        }
    }
    if nz_indices.is_empty() {
        return out;
    }
    let mut inv_acc = f.inv(acc);
    for k in (0..nz_indices.len()).rev() {
        let idx = nz_indices[k];
        let pref = prefix[k];
        out[idx] = if pref == 1 {
            inv_acc
        } else {
            f.mul(inv_acc, pref)
        };
        if k > 0 {
            inv_acc = f.mul(inv_acc, vals[idx] % f.p);
        }
    }
    out
}

#[inline]
pub fn poly_trim(mut p: Vec<u64>) -> Vec<u64> {
    while p.last() == Some(&0) {
        p.pop();
    }
    p
}

pub fn poly_eval_uncounted(coeffs: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in coeffs.iter().rev() {
        acc = mod_add_u64(mod_mul_u64(acc, x, p), c % p, p);
    }
    acc
}

pub fn poly_eval(coeffs: &[u64], x: u64, f: &mut CountedFp) -> u64 {
    if coeffs.is_empty() {
        return 0;
    }
    let mut iter = coeffs.iter().rev();
    let mut acc = *iter.next().unwrap() % f.p;
    for &c in iter {
        let prod = f.mul(acc, x);
        acc = if c == 0 { prod } else { f.add(prod, c) };
    }
    acc
}

pub fn poly_add(a: &[u64], b: &[u64], f: &mut CountedFp) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let ai = a.get(i).copied().unwrap_or(0);
        let bi = b.get(i).copied().unwrap_or(0);
        *slot = if bi == 0 {
            ai
        } else if ai == 0 {
            bi
        } else {
            f.add(ai, bi)
        };
    }
    poly_trim(out)
}

pub fn poly_sub(a: &[u64], b: &[u64], f: &mut CountedFp) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let ai = a.get(i).copied().unwrap_or(0);
        let bi = b.get(i).copied().unwrap_or(0);
        *slot = if bi == 0 {
            ai
        } else if ai == 0 {
            f.neg(bi)
        } else {
            f.sub(ai, bi)
        };
    }
    poly_trim(out)
}

pub fn poly_neg(a: &[u64], f: &mut CountedFp) -> Vec<u64> {
    poly_trim(
        a.iter()
            .map(|&c| if c == 0 { 0 } else { f.neg(c) })
            .collect(),
    )
}

pub fn poly_scale(a: &[u64], s: u64, f: &mut CountedFp) -> Vec<u64> {
    let sr = s % f.p;
    if sr == 0 || a.is_empty() {
        return vec![];
    }
    if sr == 1 {
        return poly_trim(a.to_vec());
    }
    poly_trim(
        a.iter()
            .map(|&c| if c == 0 { 0 } else { f.mul(c, sr) })
            .collect(),
    )
}

pub fn poly_monic(a: &[u64], f: &mut CountedFp) -> Vec<u64> {
    let trimmed = poly_trim(a.to_vec());
    let Some(&lead) = trimmed.last() else {
        return vec![];
    };
    if lead == 1 {
        return trimmed;
    }
    let inv_l = f.inv(lead);
    trimmed
        .into_iter()
        .map(|c| if c == 0 { 0 } else { f.mul(c, inv_l) })
        .collect()
}

fn poly_mul_schoolbook(a: &[u64], b: &[u64], f: &mut CountedFp) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return vec![];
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
            let prod = if ai == 1 {
                bj
            } else if bj == 1 {
                ai
            } else {
                f.mul(ai, bj)
            };
            out[i + j] = if out[i + j] == 0 {
                prod
            } else {
                f.add(out[i + j], prod)
            };
        }
    }
    poly_trim(out)
}

/// Subquadratic Karatsuba + schoolbook univariate multiplication in `F_p[x]`.
pub fn poly_mul(a: &[u64], b: &[u64], f: &mut CountedFp) -> Vec<u64> {
    let na = a.len();
    let nb = b.len();
    if na == 0 || nb == 0 {
        return vec![];
    }
    if na.min(nb) < KARATSUBA_THRESHOLD {
        return poly_mul_schoolbook(a, b, f);
    }
    let m = na.max(nb) / 2;
    let (a0, a1) = if na > m {
        (&a[..m], &a[m..])
    } else {
        (a, &[][..])
    };
    let (b0, b1) = if nb > m {
        (&b[..m], &b[m..])
    } else {
        (b, &[][..])
    };
    let z0 = poly_mul(a0, b0, f);
    let z2 = poly_mul(a1, b1, f);
    let a01 = poly_add(a0, a1, f);
    let b01 = poly_add(b0, b1, f);
    let z1_raw = poly_mul(&a01, &b01, f);
    let z1_sub = poly_sub(&z1_raw, &z0, f);
    let z1 = poly_sub(&z1_sub, &z2, f);

    let mut out = vec![0u64; na + nb - 1];
    for (i, &c) in z0.iter().enumerate() {
        if c != 0 {
            out[i] = c;
        }
    }
    for (i, &c) in z1.iter().enumerate() {
        if c != 0 && i + m < out.len() {
            out[i + m] = if out[i + m] == 0 {
                c
            } else {
                f.add(out[i + m], c)
            };
        }
    }
    for (i, &c) in z2.iter().enumerate() {
        if c != 0 && i + 2 * m < out.len() {
            out[i + 2 * m] = if out[i + 2 * m] == 0 {
                c
            } else {
                f.add(out[i + 2 * m], c)
            };
        }
    }
    poly_trim(out)
}

fn poly_truncate(a: &[u64], len: usize) -> Vec<u64> {
    if a.len() <= len {
        poly_trim(a.to_vec())
    } else {
        poly_trim(a[..len].to_vec())
    }
}

/// Power-series reciprocal `g(x)^(-1) mod x^k` via Newton doubling `h <- 2*h - g*h^2 mod x^(2m)`.
fn poly_inv_series(g: &[u64], k: usize, f: &mut CountedFp) -> Vec<u64> {
    assert!(
        !g.is_empty() && g[0] != 0,
        "poly_inv_series requires g(0) != 0"
    );
    let inv0 = if g[0] == 1 { 1 } else { f.inv(g[0]) };
    let mut h = vec![inv0];
    let mut m = 1usize;
    while m < k {
        let next_m = (2 * m).min(k);
        let g_trunc = poly_truncate(g, next_m);
        let h_sq = poly_truncate(&poly_mul(&h, &h, f), next_m);
        let gh2 = poly_truncate(&poly_mul(&g_trunc, &h_sq, f), next_m);
        let two_h = poly_add(&h, &h, f);
        h = poly_truncate(&poly_sub(&two_h, &gh2, f), next_m);
        m = next_m;
    }
    h
}

fn poly_divrem_schoolbook(a: &[u64], b: &[u64], f: &mut CountedFp) -> (Vec<u64>, Vec<u64>) {
    let b_trim = poly_trim(b.to_vec());
    assert!(!b_trim.is_empty(), "polynomial division by zero");
    let mut r = poly_trim(a.to_vec());
    if r.len() < b_trim.len() {
        return (vec![], r);
    }
    let mut q = vec![0u64; r.len() - b_trim.len() + 1];
    let lead_b = *b_trim.last().unwrap();
    let inv_lead = if lead_b == 1 { 1 } else { f.inv(lead_b) };
    while r.len() >= b_trim.len() && !r.is_empty() {
        let shift = r.len() - b_trim.len();
        let lead_r = *r.last().unwrap();
        let scale = if inv_lead == 1 {
            lead_r
        } else {
            f.mul(lead_r, inv_lead)
        };
        q[shift] = scale;
        r.pop();
        for (j, &bj) in b_trim[..b_trim.len() - 1].iter().enumerate() {
            if bj != 0 {
                let prod = if bj == 1 {
                    scale
                } else if scale == 1 {
                    bj
                } else {
                    f.mul(scale, bj)
                };
                r[shift + j] = if r[shift + j] == 0 {
                    f.neg(prod)
                } else {
                    f.sub(r[shift + j], prod)
                };
            }
        }
        r = poly_trim(r);
    }
    (poly_trim(q), r)
}

/// Fast univariate division with remainder `(q, r)` (`a = q*b + r`, `deg r < deg b`).
/// Uses schoolbook below `FAST_DIV_THRESHOLD` and Newton reciprocal reversal above it.
pub fn poly_divrem(a: &[u64], b: &[u64], f: &mut CountedFp) -> (Vec<u64>, Vec<u64>) {
    let b_trim = poly_trim(b.to_vec());
    assert!(!b_trim.is_empty(), "polynomial division by zero");
    let a_trim = poly_trim(a.to_vec());
    if a_trim.len() < b_trim.len() {
        return (vec![], a_trim);
    }
    let k = a_trim.len() - b_trim.len() + 1;
    if b_trim.len() < FAST_DIV_THRESHOLD || k < KARATSUBA_THRESHOLD {
        return poly_divrem_schoolbook(&a_trim, &b_trim, f);
    }
    let mut rev_a = a_trim.clone();
    rev_a.reverse();
    let mut rev_b = b_trim.clone();
    rev_b.reverse();
    let inv_rev_b = poly_inv_series(&rev_b, k, f);
    let rev_a_trunc = poly_truncate(&rev_a, k);
    let mut rev_q = poly_truncate(&poly_mul(&rev_a_trunc, &inv_rev_b, f), k);
    rev_q.resize(k, 0);
    rev_q.reverse();
    let q = poly_trim(rev_q);
    let qb = poly_mul(&q, &b_trim, f);
    let r = poly_sub(&a_trim, &qb, f);
    (q, r)
}

/// Inversion-free pseudo-remainder of `a` modulo `b` in `F_p[x]`.
pub fn poly_pseudorem(a: &[u64], b: &[u64], f: &mut CountedFp) -> Vec<u64> {
    let b_trim = poly_trim(b.to_vec());
    assert!(!b_trim.is_empty(), "poly_pseudorem division by zero");
    let mut r = poly_trim(a.to_vec());
    let nb = b_trim.len();
    if r.len() < nb {
        return r;
    }
    if nb == 1 {
        return vec![];
    }
    let lead_b = b_trim[nb - 1];
    while r.len() >= nb && !r.is_empty() {
        let nr = r.len();
        let shift = nr - nb;
        let lead_r = r[nr - 1];
        r.pop();
        if lead_b != 1 {
            for coeff in &mut r {
                if *coeff != 0 {
                    *coeff = f.mul(*coeff, lead_b);
                }
            }
        }
        for (j, &bj) in b_trim[..nb - 1].iter().enumerate() {
            if bj != 0 {
                let prod = if bj == 1 {
                    lead_r
                } else if lead_r == 1 {
                    bj
                } else {
                    f.mul(lead_r, bj)
                };
                r[shift + j] = if r[shift + j] == 0 {
                    f.neg(prod)
                } else {
                    f.sub(r[shift + j], prod)
                };
            }
        }
        r = poly_trim(r);
    }
    r
}

/// Monic univariate GCD using inversion-free pseudo-remainders + 1 final normalization.
pub fn poly_gcd(a: &[u64], b: &[u64], f: &mut CountedFp) -> Vec<u64> {
    let mut u = poly_trim(a.to_vec());
    let mut v = poly_trim(b.to_vec());
    if u.is_empty() {
        return poly_monic(&v, f);
    }
    if v.is_empty() {
        return poly_monic(&u, f);
    }
    while !v.is_empty() {
        if u.len() < v.len() {
            std::mem::swap(&mut u, &mut v);
            continue;
        }
        if v.len() == 1 {
            return vec![1];
        }
        let rem = poly_pseudorem(&u, &v, f);
        u = v;
        v = rem;
    }
    poly_monic(&u, f)
}

/// Horner Taylor shift `P(z + x0)` in `F_p[z]`.
pub fn poly_shift(coeffs: &[u64], x0: u64, f: &mut CountedFp) -> Vec<u64> {
    let trimmed = poly_trim(coeffs.to_vec());
    let x0_mod = x0 % f.p;
    if trimmed.len() <= 1 || x0_mod == 0 {
        return trimmed;
    }
    let mut res: Vec<u64> = Vec::with_capacity(trimmed.len());
    for &c in trimmed.iter().rev() {
        if res.is_empty() {
            if c != 0 {
                res.push(c);
            }
        } else {
            let mut nxt = vec![0u64; res.len() + 1];
            for (i, &ri) in res.iter().enumerate() {
                nxt[i + 1] = ri;
                if ri != 0 {
                    let prod = f.mul(ri, x0_mod);
                    nxt[i] = if nxt[i] == 0 {
                        prod
                    } else {
                        f.add(nxt[i], prod)
                    };
                }
            }
            if c != 0 {
                nxt[0] = if nxt[0] == 0 { c } else { f.add(nxt[0], c) };
            }
            res = poly_trim(nxt);
        }
    }
    res
}

pub fn poly_powmod(base: &[u64], mut exp: u64, modp: &[u64], f: &mut CountedFp) -> Vec<u64> {
    let mut out = vec![1u64];
    let (_, mut b) = poly_divrem(base, modp, f);
    while exp > 0 {
        if exp & 1 == 1 {
            let prod = poly_mul(&out, &b, f);
            out = poly_divrem(&prod, modp, f).1;
        }
        exp >>= 1;
        if exp > 0 {
            let sq = poly_mul(&b, &b, f);
            b = poly_divrem(&sq, modp, f).1;
        }
    }
    out
}

/// Deterministic non-enumerative Cantor-Zassenhaus `F_p`-rational root extractor.
/// Never scans field elements `0..p`.
pub fn cz_rational_roots(g: &[u64], f: &mut CountedFp) -> Result<Vec<u64>, String> {
    let trimmed = poly_trim(g.to_vec());
    if trimmed.len() <= 1 {
        return Ok(vec![]);
    }
    let mon = poly_monic(&trimmed, f);
    if mon.len() == 2 {
        return Ok(vec![f.neg(mon[0])]);
    }
    if mon.len() == 3 {
        return Ok(quadratic_monic_roots(mon[1], mon[0], f));
    }
    let t_poly = vec![0u64, 1];
    let tp = poly_powmod(&t_poly, f.p, &mon, f);
    let tp_minus_t = poly_sub(&tp, &t_poly, f);
    let rat = if tp_minus_t.is_empty() {
        mon
    } else {
        poly_gcd(&mon, &tp_minus_t, f)
    };
    if rat.len() <= 1 {
        return Ok(vec![]);
    }
    let mut roots = Vec::with_capacity(rat.len() - 1);
    split_monic_totally_split(&rat, f, &mut roots)?;
    roots.sort_unstable();
    roots.dedup();
    Ok(roots)
}

fn quadratic_monic_roots(b: u64, c: u64, f: &mut CountedFp) -> Vec<u64> {
    let b2 = f.mul(b, b);
    let four_c = f.mul(4 % f.p, c);
    let disc = f.sub(b2, four_c);
    let inv2 = f.p.div_ceil(2);
    let neg_b = f.neg(b);
    if disc == 0 {
        return vec![f.mul(neg_b, inv2)];
    }
    let Some(sq) = f.sqrt_counted(disc) else {
        return vec![];
    };
    let sum1 = f.add(neg_b, sq);
    let mut r1 = f.mul(sum1, inv2);
    let diff2 = f.sub(neg_b, sq);
    let mut r2 = f.mul(diff2, inv2);
    if r1 > r2 {
        std::mem::swap(&mut r1, &mut r2);
    }
    if r1 == r2 {
        vec![r1]
    } else {
        vec![r1, r2]
    }
}

fn split_monic_totally_split(
    h_in: &[u64],
    f: &mut CountedFp,
    roots: &mut Vec<u64>,
) -> Result<(), String> {
    let h = poly_monic(h_in, f);
    let deg = h.len().saturating_sub(1);
    if deg == 0 {
        return Ok(());
    }
    if deg == 1 {
        roots.push(f.neg(h[0]));
        return Ok(());
    }
    if deg == 2 {
        roots.extend(quadratic_monic_roots(h[1], h[0], f));
        return Ok(());
    }
    let half_p = (f.p - 1) / 2;
    for shift in 1..=CZ_SHIFT_CAP {
        let lin = vec![shift % f.p, 1];
        let pow = poly_powmod(&lin, half_p, &h, f);
        let cand = poly_sub(&pow, &[1], f);
        if cand.is_empty() {
            continue;
        }
        let d = poly_gcd(&h, &cand, f);
        let dd = d.len().saturating_sub(1);
        if dd > 0 && dd < deg {
            let (q, _) = poly_divrem(&h, &d, f);
            split_monic_totally_split(&d, f, roots)?;
            split_monic_totally_split(&q, f, roots)?;
            return Ok(());
        }
    }
    Err("Cantor-Zassenhaus shift cap exceeded".into())
}

/// Inversion-free univariate resultant `Res_s(a(s), b(s)) = num * den^(-1) mod p`.
/// Performs ZERO field inversions so callers can batch-invert `den` across all sample points!
pub fn pseudo_resultant_unscaled(a_in: &[u64], b_in: &[u64], f: &mut CountedFp) -> (u64, u64) {
    let mut a = poly_trim(a_in.to_vec());
    let mut b = poly_trim(b_in.to_vec());
    if a.is_empty() || b.is_empty() {
        return (0, 1);
    }
    let mut num_acc = 1u64;
    let mut den_acc = 1u64;
    let mut sign_neg = false;

    while !b.is_empty() {
        let da = a.len() - 1;
        let db = b.len() - 1;
        if da < db {
            if (da * db) & 1 == 1 {
                sign_neg = !sign_neg;
            }
            std::mem::swap(&mut a, &mut b);
            continue;
        }
        if db == 0 {
            let b0 = b[0];
            for _ in 0..da {
                num_acc = f.mul(num_acc, b0);
            }
            if sign_neg {
                num_acc = f.neg(num_acc);
            }
            return (num_acc, den_acc);
        }

        // Perform inversion-free pseudo-division `c * a = q * b + r` tracking exact `c = lead_b^steps`.
        let lead_b = b[db];
        let mut r = a;
        let mut steps = 0usize;
        while r.len() > db && !r.is_empty() {
            steps += 1;
            let nr = r.len();
            let shift = nr - (db + 1);
            let lead_r = r[nr - 1];
            r.pop();
            if lead_b != 1 {
                for coeff in &mut r {
                    if *coeff != 0 {
                        *coeff = f.mul(*coeff, lead_b);
                    }
                }
            }
            for (j, &bj) in b[..db].iter().enumerate() {
                if bj != 0 {
                    let prod = if bj == 1 {
                        lead_r
                    } else if lead_r == 1 {
                        bj
                    } else {
                        f.mul(lead_r, bj)
                    };
                    r[shift + j] = if r[shift + j] == 0 {
                        f.neg(prod)
                    } else {
                        f.sub(r[shift + j], prod)
                    };
                }
            }
            r = poly_trim(r);
        }

        if r.is_empty() {
            return (0, 1);
        }
        let dr = r.len() - 1;
        // Identity: c^db * Res(a, b) = (-1)^(da*db) * lead_b^(da - dr) * Res(b, r), where c = lead_b^steps.
        // Cancel common powers of `lead_b` between `num` exponent `(da - dr)` and `den` exponent `steps * db`!
        let num_exp = da - dr;
        let den_exp = steps * db;
        if lead_b != 1 {
            if num_exp >= den_exp {
                for _ in 0..(num_exp - den_exp) {
                    num_acc = f.mul(num_acc, lead_b);
                }
            } else {
                for _ in 0..(den_exp - num_exp) {
                    den_acc = f.mul(den_acc, lead_b);
                }
            }
        }
        if (da * db) & 1 == 1 {
            sign_neg = !sign_neg;
        }
        a = b;
        b = r;
    }
    (0, 1)
}

/// Formal derivative `P'(u)` in `F_p[u]`.
pub fn poly_derivative(a: &[u64], f: &mut CountedFp) -> Vec<u64> {
    if a.len() <= 1 {
        return vec![];
    }
    let mut out = vec![0u64; a.len() - 1];
    for (i, &c) in a.iter().enumerate().skip(1) {
        if c != 0 {
            let idx_mod = (i as u64) % f.p;
            out[i - 1] = if idx_mod == 0 {
                0
            } else if idx_mod == 1 {
                c
            } else {
                f.mul(c, idx_mod)
            };
        }
    }
    poly_trim(out)
}

/// Binary subproduct tree over `n` distinct evaluation nodes `u_0, ..., u_{n-1} in F_p`
/// supporting `O(M(n) log n)` multipoint evaluation and fast Lagrange interpolation.
#[derive(Clone, Debug)]
pub struct SubproductTree {
    nodes: Vec<u64>,
    poly: Vec<u64>,
    left: Option<Box<SubproductTree>>,
    right: Option<Box<SubproductTree>>,
}

impl SubproductTree {
    pub fn build(nodes: &[u64], f: &mut CountedFp) -> Self {
        assert!(!nodes.is_empty(), "SubproductTree requires >= 1 node");
        if nodes.len() == 1 {
            let neg_u = f.neg(nodes[0]);
            return Self {
                nodes: vec![nodes[0] % f.p],
                poly: vec![neg_u, 1],
                left: None,
                right: None,
            };
        }
        let mid = nodes.len() / 2;
        let left_tree = Self::build(&nodes[..mid], f);
        let right_tree = Self::build(&nodes[mid..], f);
        let prod = poly_mul(&left_tree.poly, &right_tree.poly, f);
        Self {
            nodes: nodes.iter().map(|&u| u % f.p).collect(),
            poly: prod,
            left: Some(Box::new(left_tree)),
            right: Some(Box::new(right_tree)),
        }
    }

    pub fn multipoint_eval(&self, g: &[u64], f: &mut CountedFp) -> Vec<u64> {
        let mut out = Vec::with_capacity(self.nodes.len());
        self.eval_into(g, f, &mut out);
        out
    }

    fn eval_into(&self, g: &[u64], f: &mut CountedFp, out: &mut Vec<u64>) {
        if g.is_empty() {
            out.resize(out.len() + self.nodes.len(), 0);
            return;
        }
        if self.nodes.len() == 1 {
            out.push(poly_eval(g, self.nodes[0], f));
            return;
        }
        // Short-circuit when `deg(g)` is already small enough to use direct Horner on a tiny leaf!
        if self.nodes.len() <= 4 || g.len() <= 2 {
            for &u in &self.nodes {
                out.push(poly_eval(g, u, f));
            }
            return;
        }
        let left = self.left.as_ref().unwrap();
        let right = self.right.as_ref().unwrap();
        let g_left = if g.len() < left.poly.len() {
            g.to_vec()
        } else {
            poly_divrem(g, &left.poly, f).1
        };
        let g_right = if g.len() < right.poly.len() {
            g.to_vec()
        } else {
            poly_divrem(g, &right.poly, f).1
        };
        left.eval_into(&g_left, f, out);
        right.eval_into(&g_right, f, out);
    }

    /// Precompute barycentric derivative weights `w_i = 1 / M'(u_i)` in `1` batch inversion,
    /// enabling multiple polynomials (`E_1(u), E_0(u)`) to share the same tree & weights!
    pub fn barycentric_inv_derivatives(&self, f: &mut CountedFp) -> Vec<u64> {
        let deriv = poly_derivative(&self.poly, f);
        let d_vals = self.multipoint_eval(&deriv, f);
        batch_invert_allow_zero(&d_vals, f)
    }

    pub fn interpolate_with_weights(
        &self,
        ys: &[u64],
        inv_derivs: &[u64],
        f: &mut CountedFp,
    ) -> Vec<u64> {
        assert_eq!(ys.len(), self.nodes.len());
        assert_eq!(inv_derivs.len(), self.nodes.len());
        let mut scaled = vec![0u64; ys.len()];
        for i in 0..ys.len() {
            if ys[i] != 0 {
                scaled[i] = f.mul(ys[i], inv_derivs[i]);
            }
        }
        self.combine_recursive(&scaled, f)
    }

    pub fn interpolate(&self, ys: &[u64], f: &mut CountedFp) -> Vec<u64> {
        let inv_derivs = self.barycentric_inv_derivatives(f);
        self.interpolate_with_weights(ys, &inv_derivs, f)
    }

    fn combine_recursive(&self, c_slice: &[u64], f: &mut CountedFp) -> Vec<u64> {
        if self.nodes.len() == 1 {
            return if c_slice[0] == 0 {
                vec![]
            } else {
                vec![c_slice[0]]
            };
        }
        let mid = self.nodes.len() / 2;
        let left = self.left.as_ref().unwrap();
        let right = self.right.as_ref().unwrap();
        let r_left = left.combine_recursive(&c_slice[..mid], f);
        let r_right = right.combine_recursive(&c_slice[mid..], f);
        match (r_left.is_empty(), r_right.is_empty()) {
            (true, true) => vec![],
            (false, true) => poly_mul(&r_left, &right.poly, f),
            (true, false) => poly_mul(&r_right, &left.poly, f),
            (false, false) => {
                let p1 = poly_mul(&r_left, &right.poly, f);
                let p2 = poly_mul(&r_right, &left.poly, f);
                poly_add(&p1, &p2, f)
            }
        }
    }
}
