//! Panel 3: Modular Curve `X_0(ell)` (`Phi_2, Phi_3`) & Hecke Correspondence `T_ell` Linearity Audit
//! (`ell in {2, 3, 5}`, `48` ordinary prime-order curves across `12b..18b`, `624` explicit Velu
//! isogenies + duals, and `640` verified cold E2E ECDLP solves vs `W = 16` `cyclefree_pollard_rho`).

use std::collections::HashMap;

use crate::arith::{
    add_mod_u64, batch_invert_mod_u64, certify_ordinary_prime_order, inv_mod_u64, is_prime_u64,
    legendre_u64, mul_mod_u64, neg_mod_u64, solve_cyclefree_pollard_rho_w16,
    sub_mod_u64, FpCurve, FpPoint, OpCounter, SplitMix64,
};

// ============================================================================
// Generic Extension Field `F_{p^k} = F_p[t] / (modulus(t))` (`k in 1..=3`)
// ============================================================================

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct FpkCtx {
    pub p: u64,
    pub deg: usize,
    /// Monic irreducible polynomial `t^deg + mod_coeffs[deg-1]*t^{deg-1} + ... + mod_coeffs[0]`
    /// stored as `mod_coeffs` of length `deg` (lower coefficients).
    pub mod_low: Vec<u64>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct FpkElem {
    pub c: Vec<u64>,
}

impl FpkCtx {
    #[must_use]
    pub fn fp(p: u64) -> Self {
        Self {
            p,
            deg: 1,
            mod_low: vec![0],
        }
    }

    #[must_use]
    pub fn from_monic(p: u64, monic: &[u64]) -> Self {
        let deg = monic.len() - 1;
        debug_assert!(deg >= 1 && monic[deg] == 1);
        Self {
            p,
            deg,
            mod_low: monic[..deg].to_vec(),
        }
    }

    #[must_use]
    pub fn zero(&self) -> FpkElem {
        FpkElem {
            c: vec![0; self.deg],
        }
    }

    #[must_use]
    pub fn embed_fp(&self, v: u64) -> FpkElem {
        let mut c = vec![0; self.deg];
        c[0] = v % self.p;
        FpkElem { c }
    }

    #[must_use]
    pub fn embed_i128(&self, v: i128) -> FpkElem {
        self.embed_fp(v.rem_euclid(self.p as i128) as u64)
    }

    #[must_use]
    pub fn generator(&self) -> FpkElem {
        let mut c = vec![0; self.deg];
        if self.deg == 1 {
            c[0] = neg_mod_u64(self.mod_low[0], self.p);
        } else {
            c[1] = 1;
        }
        FpkElem { c }
    }

    #[must_use]
    pub fn is_zero(&self, a: &FpkElem) -> bool {
        a.c.iter().all(|&v| v == 0)
    }

    #[must_use]
    pub fn is_in_fp(&self, a: &FpkElem) -> bool {
        a.c[1..].iter().all(|&v| v == 0)
    }

    #[must_use]
    pub fn add(&self, a: &FpkElem, b: &FpkElem) -> FpkElem {
        let mut c = Vec::with_capacity(self.deg);
        for i in 0..self.deg {
            c.push(add_mod_u64(a.c[i], b.c[i], self.p));
        }
        FpkElem { c }
    }

    #[must_use]
    pub fn sub(&self, a: &FpkElem, b: &FpkElem) -> FpkElem {
        let mut c = Vec::with_capacity(self.deg);
        for i in 0..self.deg {
            c.push(sub_mod_u64(a.c[i], b.c[i], self.p));
        }
        FpkElem { c }
    }

    #[must_use]
    pub fn neg(&self, a: &FpkElem) -> FpkElem {
        FpkElem {
            c: a.c.iter().map(|&v| neg_mod_u64(v, self.p)).collect(),
        }
    }

    #[must_use]
    pub fn scale(&self, s: u64, a: &FpkElem) -> FpkElem {
        let sm = s % self.p;
        FpkElem {
            c: a.c.iter().map(|&v| mul_mod_u64(sm, v, self.p)).collect(),
        }
    }

    #[must_use]
    pub fn mul(&self, a: &FpkElem, b: &FpkElem) -> FpkElem {
        let d = self.deg;
        if d == 1 {
            return FpkElem {
                c: vec![mul_mod_u64(a.c[0], b.c[0], self.p)],
            };
        }
        let mut prod = vec![0u64; 2 * d - 1];
        for i in 0..d {
            if a.c[i] == 0 {
                continue;
            }
            for j in 0..d {
                if b.c[j] == 0 {
                    continue;
                }
                prod[i + j] = add_mod_u64(prod[i + j], mul_mod_u64(a.c[i], b.c[j], self.p), self.p);
            }
        }
        for i in (d..(2 * d - 1)).rev() {
            let coef = prod[i];
            if coef == 0 {
                continue;
            }
            prod[i] = 0;
            for j in 0..d {
                prod[i - d + j] = sub_mod_u64(
                    prod[i - d + j],
                    mul_mod_u64(coef, self.mod_low[j], self.p),
                    self.p,
                );
            }
        }
        prod.truncate(d);
        FpkElem { c: prod }
    }

    #[must_use]
    pub fn pow_u128(&self, base: &FpkElem, mut exp: u128) -> FpkElem {
        let mut acc = self.embed_fp(1);
        let mut b = base.clone();
        for _ in 0..128 {
            if exp == 0 {
                break;
            }
            if (exp & 1) == 1 {
                acc = self.mul(&acc, &b);
            }
            exp >>= 1;
            if exp > 0 {
                b = self.mul(&b, &b);
            }
        }
        acc
    }

    #[must_use]
    pub fn inv(&self, a: &FpkElem) -> Option<FpkElem> {
        if self.is_zero(a) {
            return None;
        }
        if self.deg == 1 {
            return inv_mod_u64(a.c[0], self.p).map(|v| FpkElem { c: vec![v] });
        }
        // Extended Euclidean algorithm in F_p[t]
        let mut r0 = self.mod_low.clone();
        r0.push(1);
        let mut r1 = a.c.clone();
        fp_poly_trim(&mut r1);
        let mut t0 = vec![0u64];
        let mut t1 = vec![1u64];
        for _ in 0..32 {
            if r1.is_empty() {
                break;
            }
            let (q, rem) = fp_poly_divmod(&r0, &r1, self.p);
            let qt1 = fp_poly_mul(&q, &t1, self.p);
            let t2 = fp_poly_sub(&t0, &qt1, self.p);
            r0 = r1;
            r1 = rem;
            t0 = t1;
            t1 = t2;
        }
        if r0.len() != 1 || r0[0] == 0 {
            return None;
        }
        let inv_c = inv_mod_u64(r0[0], self.p)?;
        let mut out = vec![0u64; self.deg];
        for (i, &v) in t0.iter().enumerate() {
            if i < self.deg {
                out[i] = mul_mod_u64(v, inv_c, self.p);
            }
        }
        Some(FpkElem { c: out })
    }
}

// ============================================================================
// Polynomial Arithmetic over `F_p` and `F_{p^k}` + Root Finding
// ============================================================================

fn fp_poly_trim(f: &mut Vec<u64>) {
    while f.last() == Some(&0) {
        f.pop();
    }
}

fn fp_poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        out.push(sub_mod_u64(av, bv, p));
    }
    fp_poly_trim(&mut out);
    out
}

fn fp_poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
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
            out[i + j] = add_mod_u64(out[i + j], mul_mod_u64(ai, bj, p), p);
        }
    }
    fp_poly_trim(&mut out);
    out
}

fn fp_poly_divmod(a: &[u64], b: &[u64], p: u64) -> (Vec<u64>, Vec<u64>) {
    let mut rem = a.to_vec();
    fp_poly_trim(&mut rem);
    let mut bv = b.to_vec();
    fp_poly_trim(&mut bv);
    let db = bv.len() - 1;
    if rem.len() <= db {
        return (Vec::new(), rem);
    }
    let inv_lead = inv_mod_u64(bv[db], p).expect("nonzero lead coeff");
    let mut q = vec![0u64; rem.len() - db];
    for i in (db..rem.len()).rev() {
        let coef = mul_mod_u64(rem[i], inv_lead, p);
        q[i - db] = coef;
        if coef != 0 {
            for j in 0..=db {
                rem[i - db + j] = sub_mod_u64(rem[i - db + j], mul_mod_u64(coef, bv[j], p), p);
            }
        }
    }
    fp_poly_trim(&mut q);
    fp_poly_trim(&mut rem);
    (q, rem)
}

fn fp_poly_monic(mut a: Vec<u64>, p: u64) -> Vec<u64> {
    fp_poly_trim(&mut a);
    if let Some(&lead) = a.last() {
        let inv = inv_mod_u64(lead, p).expect("nonzero lead");
        for v in &mut a {
            *v = mul_mod_u64(*v, inv, p);
        }
    }
    a
}

fn fp_poly_gcd(mut a: Vec<u64>, mut b: Vec<u64>, p: u64) -> Vec<u64> {
    fp_poly_trim(&mut a);
    fp_poly_trim(&mut b);
    for _ in 0..64 {
        if b.is_empty() {
            return fp_poly_monic(a, p);
        }
        let (_, r) = fp_poly_divmod(&a, &b, p);
        a = b;
        b = r;
    }
    fp_poly_monic(a, p)
}

fn fp_poly_powmod(base: &[u64], mut exp: u64, modulus: &[u64], p: u64) -> Vec<u64> {
    let mut acc = vec![1u64];
    let mut b = fp_poly_divmod(base, modulus, p).1;
    for _ in 0..64 {
        if exp == 0 {
            break;
        }
        if (exp & 1) == 1 {
            let prod = fp_poly_mul(&acc, &b, p);
            acc = fp_poly_divmod(&prod, modulus, p).1;
        }
        exp >>= 1;
        if exp > 0 {
            let sq = fp_poly_mul(&b, &b, p);
            b = fp_poly_divmod(&sq, modulus, p).1;
        }
    }
    acc
}

/// Find all `F_p`-rational roots of a square-free polynomial `f(x) in F_p[x]`, charging `ops` optionally.
fn fp_poly_roots(f: &[u64], p: u64, rng: &mut SplitMix64, ops: &mut OpCounter) -> Vec<u64> {
    let mut fm = fp_poly_monic(f.to_vec(), p);
    if fm.len() <= 1 {
        return Vec::new();
    }
    // Compute gcd(f(x), x^p - x)
    let xp = fp_poly_powmod(&[0, 1], p, &fm, p);
    // Charge approximate polynomial exponentiation work (~deg^2 * log2(p) muls)
    let deg = fm.len() - 1;
    let bits = 64 - p.leading_zeros() as u64;
    ops.fp_mul += (deg as u64) * (deg as u64) * bits * 2;
    let xpx = fp_poly_sub(&xp, &[0, 1], p);
    let g = fp_poly_gcd(fm.clone(), xpx, p);
    if g.len() <= 1 {
        return Vec::new();
    }
    fm = g;
    let mut stack = vec![fm];
    let mut roots = Vec::new();
    for _ in 0..128 {
        let Some(cur) = stack.pop() else { break };
        if cur.len() == 2 {
            roots.push(neg_mod_u64(cur[0], p));
            continue;
        }
        if cur.len() <= 1 {
            continue;
        }
        let mut split = false;
        for _ in 0..64 {
            let shift = rng.next_range(p);
            let lin = vec![shift, 1];
            let pw = fp_poly_powmod(&lin, (p - 1) / 2, &cur, p);
            ops.fp_mul += (cur.len() as u64) * (cur.len() as u64) * bits;
            let pw_m1 = fp_poly_sub(&pw, &[1], p);
            let d = fp_poly_gcd(cur.clone(), pw_m1, p);
            if d.len() > 1 && d.len() < cur.len() {
                let (q, _) = fp_poly_divmod(&cur, &d, p);
                stack.push(fp_poly_monic(d, p));
                stack.push(fp_poly_monic(q, p));
                split = true;
                break;
            }
        }
        assert!(split, "Cantor-Zassenhaus failed to split linear factors over F_p");
    }
    roots.sort_unstable();
    roots
}

// Polynomials over F_{p^k} for splitting psi_5(x) over F_{p^2}
fn fpk_poly_trim(ctx: &FpkCtx, f: &mut Vec<FpkElem>) {
    while let Some(last) = f.last() {
        if ctx.is_zero(last) {
            f.pop();
        } else {
            break;
        }
    }
}

fn fpk_poly_sub(ctx: &FpkCtx, a: &[FpkElem], b: &[FpkElem]) -> Vec<FpkElem> {
    let n = a.len().max(b.len());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let av = if i < a.len() { a[i].clone() } else { ctx.zero() };
        let bv = if i < b.len() { b[i].clone() } else { ctx.zero() };
        out.push(ctx.sub(&av, &bv));
    }
    fpk_poly_trim(ctx, &mut out);
    out
}

fn fpk_poly_mul(ctx: &FpkCtx, a: &[FpkElem], b: &[FpkElem]) -> Vec<FpkElem> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![ctx.zero(); a.len() + b.len() - 1];
    for (i, ai) in a.iter().enumerate() {
        if ctx.is_zero(ai) {
            continue;
        }
        for (j, bj) in b.iter().enumerate() {
            if ctx.is_zero(bj) {
                continue;
            }
            let pr = ctx.mul(ai, bj);
            out[i + j] = ctx.add(&out[i + j], &pr);
        }
    }
    fpk_poly_trim(ctx, &mut out);
    out
}

fn fpk_poly_divmod(ctx: &FpkCtx, a: &[FpkElem], b: &[FpkElem]) -> (Vec<FpkElem>, Vec<FpkElem>) {
    let mut rem = a.to_vec();
    fpk_poly_trim(ctx, &mut rem);
    let mut bv = b.to_vec();
    fpk_poly_trim(ctx, &mut bv);
    let db = bv.len() - 1;
    if rem.len() <= db {
        return (Vec::new(), rem);
    }
    let inv_lead = ctx.inv(&bv[db]).expect("nonzero lead in Fpk");
    let mut q = vec![ctx.zero(); rem.len() - db];
    for i in (db..rem.len()).rev() {
        let coef = ctx.mul(&rem[i], &inv_lead);
        q[i - db] = coef.clone();
        if !ctx.is_zero(&coef) {
            for j in 0..=db {
                let pr = ctx.mul(&coef, &bv[j]);
                rem[i - db + j] = ctx.sub(&rem[i - db + j], &pr);
            }
        }
    }
    fpk_poly_trim(ctx, &mut q);
    fpk_poly_trim(ctx, &mut rem);
    (q, rem)
}

fn fpk_poly_monic(ctx: &FpkCtx, mut a: Vec<FpkElem>) -> Vec<FpkElem> {
    fpk_poly_trim(ctx, &mut a);
    if let Some(lead) = a.last().cloned() {
        let inv = ctx.inv(&lead).expect("nonzero lead");
        for v in &mut a {
            *v = ctx.mul(v, &inv);
        }
    }
    a
}

fn fpk_poly_gcd(ctx: &FpkCtx, mut a: Vec<FpkElem>, mut b: Vec<FpkElem>) -> Vec<FpkElem> {
    fpk_poly_trim(ctx, &mut a);
    fpk_poly_trim(ctx, &mut b);
    for _ in 0..64 {
        if b.is_empty() {
            return fpk_poly_monic(ctx, a);
        }
        let (_, r) = fpk_poly_divmod(ctx, &a, &b);
        a = b;
        b = r;
    }
    fpk_poly_monic(ctx, a)
}

fn fpk_poly_powmod(ctx: &FpkCtx, base: &[FpkElem], mut exp: u128, modulus: &[FpkElem]) -> Vec<FpkElem> {
    let mut acc = vec![ctx.embed_fp(1)];
    let mut b = fpk_poly_divmod(ctx, base, modulus).1;
    for _ in 0..128 {
        if exp == 0 {
            break;
        }
        if (exp & 1) == 1 {
            let pr = fpk_poly_mul(ctx, &acc, &b);
            acc = fpk_poly_divmod(ctx, &pr, modulus).1;
        }
        exp >>= 1;
        if exp > 0 {
            let sq = fpk_poly_mul(ctx, &b, &b);
            b = fpk_poly_divmod(ctx, &sq, modulus).1;
        }
    }
    acc
}

/// Split a completely-splitting square-free polynomial over `F_{p^2}` into all its roots.
fn fpk_split_roots(ctx: &FpkCtx, f: &[FpkElem], rng: &mut SplitMix64) -> Vec<FpkElem> {
    let q_order: u128 = (ctx.p as u128).pow(ctx.deg as u32);
    let half_qm1 = (q_order - 1) / 2;
    let mut stack = vec![fpk_poly_monic(ctx, f.to_vec())];
    let mut roots = Vec::new();
    for _ in 0..256 {
        let Some(cur) = stack.pop() else { break };
        if cur.len() == 2 {
            roots.push(ctx.neg(&cur[0]));
            continue;
        }
        if cur.len() <= 1 {
            continue;
        }
        let mut split = false;
        for _ in 0..96 {
            let mut c_rand = Vec::with_capacity(ctx.deg);
            for _ in 0..ctx.deg {
                c_rand.push(rng.next_range(ctx.p));
            }
            let lin = vec![FpkElem { c: c_rand }, ctx.embed_fp(1)];
            let pw = fpk_poly_powmod(ctx, &lin, half_qm1, &cur);
            let pw_m1 = fpk_poly_sub(ctx, &pw, &[ctx.embed_fp(1)]);
            let d = fpk_poly_gcd(ctx, cur.clone(), pw_m1);
            if d.len() > 1 && d.len() < cur.len() {
                let (q, _) = fpk_poly_divmod(ctx, &cur, &d);
                stack.push(fpk_poly_monic(ctx, d));
                stack.push(fpk_poly_monic(ctx, q));
                split = true;
                break;
            }
        }
        assert!(split, "Fpk Cantor-Zassenhaus failed to split polynomial");
    }
    roots
}

// ============================================================================
// Classical Modular Polynomials `Phi_2(X, Y)` and `Phi_3(X, Y)` over `F_{p^k}`
// ============================================================================

#[must_use]
pub fn eval_phi2_fpk(ctx: &FpkCtx, x: &FpkElem, y: &FpkElem) -> FpkElem {
    let x2 = ctx.mul(x, x);
    let x3 = ctx.mul(&x2, x);
    let y2 = ctx.mul(y, y);
    let y3 = ctx.mul(&y2, y);
    let xy = ctx.mul(x, y);
    let x2y2 = ctx.mul(&x2, &y2);

    let mut acc = ctx.add(&x3, &y3);
    acc = ctx.sub(&acc, &x2y2);
    let t1 = ctx.mul(&ctx.embed_i128(1488), &ctx.add(&ctx.mul(&x2, y), &ctx.mul(x, &y2)));
    acc = ctx.add(&acc, &t1);
    let t2 = ctx.mul(&ctx.embed_i128(-162_000), &ctx.add(&x2, &y2));
    acc = ctx.add(&acc, &t2);
    let t3 = ctx.mul(&ctx.embed_i128(40_773_375), &xy);
    acc = ctx.add(&acc, &t3);
    let t4 = ctx.mul(&ctx.embed_i128(8_748_000_000), &ctx.add(x, y));
    acc = ctx.add(&acc, &t4);
    ctx.add(&acc, &ctx.embed_i128(-157_464_000_000_000))
}

#[must_use]
pub fn eval_phi3_fpk(ctx: &FpkCtx, x: &FpkElem, y: &FpkElem) -> FpkElem {
    let x2 = ctx.mul(x, x);
    let x3 = ctx.mul(&x2, x);
    let x4 = ctx.mul(&x2, &x2);
    let y2 = ctx.mul(y, y);
    let y3 = ctx.mul(&y2, y);
    let y4 = ctx.mul(&y2, &y2);
    let xy = ctx.mul(x, y);

    let mut acc = ctx.add(&x4, &y4);
    acc = ctx.sub(&acc, &ctx.mul(&x3, &y3));
    acc = ctx.add(
        &acc,
        &ctx.mul(&ctx.embed_i128(2232), &ctx.add(&ctx.mul(&x3, &y2), &ctx.mul(&x2, &y3))),
    );
    acc = ctx.add(
        &acc,
        &ctx.mul(&ctx.embed_i128(-1_069_956), &ctx.add(&ctx.mul(&x3, y), &ctx.mul(x, &y3))),
    );
    acc = ctx.add(&acc, &ctx.mul(&ctx.embed_i128(36_864_000), &ctx.add(&x3, &y3)));
    acc = ctx.add(&acc, &ctx.mul(&ctx.embed_i128(2_587_918_086), &ctx.mul(&x2, &y2)));
    acc = ctx.add(
        &acc,
        &ctx.mul(
            &ctx.embed_i128(8_900_222_976_000),
            &ctx.add(&ctx.mul(&x2, y), &ctx.mul(x, &y2)),
        ),
    );
    acc = ctx.add(
        &acc,
        &ctx.mul(&ctx.embed_i128(452_984_832_000_000), &ctx.add(&x2, &y2)),
    );
    acc = ctx.add(
        &acc,
        &ctx.mul(&ctx.embed_i128(-770_845_966_336_000_000), &xy),
    );
    ctx.add(
        &acc,
        &ctx.mul(&ctx.embed_i128(1_855_425_871_872_000_000_000), &ctx.add(x, y)),
    )
}

#[must_use]
fn j_inv_fpk(ctx: &FpkCtx, a: &FpkElem, b: &FpkElem) -> FpkElem {
    let a3 = ctx.mul(&ctx.mul(a, a), a);
    let b2 = ctx.mul(b, b);
    let four_a3 = ctx.scale(4, &a3);
    let disc = ctx.add(&four_a3, &ctx.scale(27, &b2));
    let num = ctx.scale(1728, &four_a3);
    ctx.mul(&num, &ctx.inv(&disc).expect("nonsingular E_i"))
}

// ============================================================================
// Exact Elliptic Division Polynomials `psi_3(x)` and `psi_5(x)` over `F_p`
// ============================================================================

#[must_use]
pub fn psi3_poly_fp(a: u64, b: u64, p: u64) -> Vec<u64> {
    // 3 x^4 + 6 a x^2 + 12 b x - a^2
    vec![
        neg_mod_u64(mul_mod_u64(a, a, p), p),
        mul_mod_u64(12 % p, b, p),
        mul_mod_u64(6 % p, a, p),
        0,
        3 % p,
    ]
}

#[must_use]
pub fn psi5_poly_fp(a: u64, b: u64, p: u64) -> Vec<u64> {
    // psi_5 = (psi_4 / 2y) * (2y)^4 - psi_3^3 where:
    //   psi_4 / (2y) = 2*(x^6 + 5 a x^4 + 20 b x^3 - 5 a^2 x^2 - 4 a b x - 8 b^2 - a^3)
    //   (2y)^4 = 16*(x^3 + a x + b)^2
    // Wait: exact recurrence: psi_5 = psi_4 * psi_2^3 - psi_1 * psi_3^3?
    // Check standard Silverman Ex 3.7: psi_{2m+1} = psi_{m+2} * psi_m^3 - psi_{m-1} * psi_{m+1}^3!
    // For m = 2: psi_5 = psi_4 * psi_2^3 - psi_1 * psi_3^3!
    // Since psi_2 = 2y and psi_4 = 4y * f_4(x):
    // psi_4 * psi_2^3 = 4y * f_4(x) * 8 y^3 = 32 y^4 f_4(x) = 32 (x^3 + ax + b)^2 f_4(x)!
    // Wait: check leading coeff: 32 * 1 * 1 - (3)^3 = 32 - 27 = 5! EXACT!
    let a2 = mul_mod_u64(a, a, p);
    let a3 = mul_mod_u64(a2, a, p);
    let b2 = mul_mod_u64(b, b, p);
    let ab = mul_mod_u64(a, b, p);
    let f4 = vec![
        sub_mod_u64(neg_mod_u64(mul_mod_u64(8 % p, b2, p), p), a3, p),
        neg_mod_u64(mul_mod_u64(4 % p, ab, p), p),
        neg_mod_u64(mul_mod_u64(5 % p, a2, p), p),
        mul_mod_u64(20 % p, b, p),
        mul_mod_u64(5 % p, a, p),
        0,
        1,
    ];
    let q = vec![b, a, 0, 1];
    let q2 = fp_poly_mul(&q, &q, p);
    let term1_raw = fp_poly_mul(&q2, &f4, p);
    let term1: Vec<u64> = term1_raw.into_iter().map(|v| mul_mod_u64(32 % p, v, p)).collect();
    let p3 = psi3_poly_fp(a, b, p);
    let p3_2 = fp_poly_mul(&p3, &p3, p);
    let p3_3 = fp_poly_mul(&p3_2, &p3, p);
    fp_poly_sub(&term1, &p3_3, p)
}

// ============================================================================
// Explicit Velu Isogenies + Duals over `F_{p^k}` (`ell in {2, 3, 5}`)
// ============================================================================

#[derive(Clone, Debug)]
struct VeluIsoFpk {
    ell: u64,
    a_cod: FpkElem,
    b_cod: FpkElem,
    /// Pairs `(x_q, v_q, u_q)` for each kernel representative `Q in F^+` (`u_q = 0` for 2-torsion).
    terms: Vec<(FpkElem, FpkElem, FpkElem)>,
    scale_x: FpkElem,
    scale_y: FpkElem,
}

impl VeluIsoFpk {
    fn from_deg2(ctx: &FpkCtx, a: &FpkElem, b: &FpkElem, x0: &FpkElem) -> Self {
        let x0_2 = ctx.mul(x0, x0);
        let v = ctx.add(&ctx.scale(3, &x0_2), a);
        let a_cod = ctx.sub(a, &ctx.scale(5, &v));
        let b_cod = ctx.sub(b, &ctx.scale(7, &ctx.mul(x0, &v)));
        Self {
            ell: 2,
            a_cod,
            b_cod,
            terms: vec![(x0.clone(), v, ctx.zero())],
            scale_x: ctx.embed_fp(1),
            scale_y: ctx.embed_fp(1),
        }
    }

    fn from_odd(ctx: &FpkCtx, ell: u64, a: &FpkElem, b: &FpkElem, xs: &[FpkElem]) -> Self {
        let mut terms = Vec::with_capacity(xs.len());
        let mut v_tot = ctx.zero();
        let mut w_tot = ctx.zero();
        for xq in xs {
            let x2 = ctx.mul(xq, xq);
            let x3 = ctx.mul(&x2, xq);
            let gx = ctx.add(&ctx.scale(3, &x2), a);
            let vq = ctx.scale(2, &gx);
            let rhs = ctx.add(&ctx.add(&x3, &ctx.mul(a, xq)), b);
            let uq = ctx.scale(4, &rhs);
            let wq = ctx.add(&uq, &ctx.mul(xq, &vq));
            v_tot = ctx.add(&v_tot, &vq);
            w_tot = ctx.add(&w_tot, &wq);
            terms.push((xq.clone(), vq, uq));
        }
        let a_cod = ctx.sub(a, &ctx.scale(5, &v_tot));
        let b_cod = ctx.sub(b, &ctx.scale(7, &w_tot));
        Self {
            ell,
            a_cod,
            b_cod,
            terms,
            scale_x: ctx.embed_fp(1),
            scale_y: ctx.embed_fp(1),
        }
    }

    fn with_dual_scaling(mut self, ctx: &FpkCtx) -> Self {
        let inv_ell = inv_mod_u64(self.ell, ctx.p).expect("ell unit");
        let inv2 = mul_mod_u64(inv_ell, inv_ell, ctx.p);
        let inv3 = mul_mod_u64(inv2, inv_ell, ctx.p);
        self.scale_x = ctx.embed_fp(inv2);
        self.scale_y = ctx.embed_fp(inv3);
        self
    }

    fn eval_x(&self, ctx: &FpkCtx, x: &FpkElem) -> FpkElem {
        let mut x_out = x.clone();
        for (xq, vq, uq) in &self.terms {
            let dx = ctx.sub(x, xq);
            let inv_dx = ctx.inv(&dx).expect("point not in kernel");
            let inv_dx2 = ctx.mul(&inv_dx, &inv_dx);
            x_out = ctx.add(&x_out, &ctx.mul(vq, &inv_dx));
            if !ctx.is_zero(uq) {
                x_out = ctx.add(&x_out, &ctx.mul(uq, &inv_dx2));
            }
        }
        ctx.mul(&x_out, &self.scale_x)
    }

    fn eval_pt(&self, ctx: &FpkCtx, x: &FpkElem, y: &FpkElem) -> (FpkElem, FpkElem) {
        let mut x_out = x.clone();
        let mut dy_sum = ctx.zero();
        for (xq, vq, uq) in &self.terms {
            let dx = ctx.sub(x, xq);
            let inv_dx = ctx.inv(&dx).expect("point not in kernel");
            let inv_dx2 = ctx.mul(&inv_dx, &inv_dx);
            x_out = ctx.add(&x_out, &ctx.mul(vq, &inv_dx));
            dy_sum = ctx.add(&dy_sum, &ctx.mul(vq, &inv_dx2));
            if !ctx.is_zero(uq) {
                let inv_dx3 = ctx.mul(&inv_dx2, &inv_dx);
                x_out = ctx.add(&x_out, &ctx.mul(uq, &inv_dx2));
                dy_sum = ctx.add(&dy_sum, &ctx.mul(&ctx.scale(2, uq), &inv_dx3));
            }
        }
        let y_factor = ctx.sub(&ctx.embed_fp(1), &dy_sum);
        let y_out = ctx.mul(y, &y_factor);
        (ctx.mul(&x_out, &self.scale_x), ctx.mul(&y_out, &self.scale_y))
    }
}

/// Pure `F_p`-rational 3-isogeny + dual for benchmark arms (zero extension arithmetic).
#[derive(Clone, Copy, Debug)]
struct RationalIso3Fp {
    p: u64,
    x0: u64,
    v: u64,
    u: u64,
    cod_curve: FpCurve,
    dual_x0: u64,
    dual_v: u64,
    dual_u: u64,
    inv9: u64,
    inv27: u64,
}

impl RationalIso3Fp {
    fn new(curve: &FpCurve, x0: u64, ops: &mut OpCounter) -> Self {
        let p = curve.p;
        let x0_2 = mul_mod_u64(x0, x0, p);
        let x0_3 = mul_mod_u64(x0_2, x0, p);
        let gx = add_mod_u64(mul_mod_u64(3 % p, x0_2, p), curve.a, p);
        let v = add_mod_u64(gx, gx, p);
        let rhs = add_mod_u64(add_mod_u64(x0_3, mul_mod_u64(curve.a, x0, p), p), curve.b, p);
        let u = mul_mod_u64(4 % p, rhs, p);
        let w = add_mod_u64(u, mul_mod_u64(x0, v, p), p);
        let a_p = sub_mod_u64(curve.a, mul_mod_u64(5 % p, v, p), p);
        let b_p = sub_mod_u64(curve.b, mul_mod_u64(7 % p, w, p), p);

        // Dual 3-isogeny kernel on E' is x0' = -3 * x0 mod p
        let dual_x0 = neg_mod_u64(mul_mod_u64(3 % p, x0, p), p);
        let dx2 = mul_mod_u64(dual_x0, dual_x0, p);
        let dx3 = mul_mod_u64(dx2, dual_x0, p);
        let dgx = add_mod_u64(mul_mod_u64(3 % p, dx2, p), a_p, p);
        let dual_v = add_mod_u64(dgx, dgx, p);
        let drhs = add_mod_u64(add_mod_u64(dx3, mul_mod_u64(a_p, dual_x0, p), p), b_p, p);
        let dual_u = mul_mod_u64(4 % p, drhs, p);

        let inv3 = inv_mod_u64(3, p).expect("3 unit");
        let inv9 = mul_mod_u64(inv3, inv3, p);
        let inv27 = mul_mod_u64(inv9, inv3, p);
        ops.fp_mul += 16;
        ops.fp_inv += 1;

        Self {
            p,
            x0,
            v,
            u,
            cod_curve: FpCurve {
                p,
                a: a_p,
                b: b_p,
                order: curve.order,
            },
            dual_x0,
            dual_v,
            dual_u,
            inv9,
            inv27,
        }
    }

    fn eval_forward(&self, pt: FpPoint, ops: &mut OpCounter) -> FpPoint {
        let FpPoint::Affine { x, y } = pt else {
            return FpPoint::Infinity;
        };
        let p = self.p;
        let dx = sub_mod_u64(x, self.x0, p);
        let inv = inv_mod_u64(dx, p).expect("prime order not in 3-kernel");
        let inv2 = mul_mod_u64(inv, inv, p);
        let inv3 = mul_mod_u64(inv2, inv, p);
        let xp = add_mod_u64(
            add_mod_u64(x, mul_mod_u64(self.v, inv, p), p),
            mul_mod_u64(self.u, inv2, p),
            p,
        );
        let dy = add_mod_u64(
            mul_mod_u64(self.v, inv2, p),
            mul_mod_u64(add_mod_u64(self.u, self.u, p), inv3, p),
            p,
        );
        let yp = mul_mod_u64(y, sub_mod_u64(1, dy, p), p);
        ops.fp_inv += 1;
        ops.fp_sqr += 1;
        ops.fp_mul += 6;
        FpPoint::Affine { x: xp, y: yp }
    }

    fn eval_dual(&self, pt: FpPoint, ops: &mut OpCounter) -> FpPoint {
        let FpPoint::Affine { x, y } = pt else {
            return FpPoint::Infinity;
        };
        let p = self.p;
        let dx = sub_mod_u64(x, self.dual_x0, p);
        let inv = inv_mod_u64(dx, p).expect("prime order not in dual 3-kernel");
        let inv2 = mul_mod_u64(inv, inv, p);
        let inv3 = mul_mod_u64(inv2, inv, p);
        let xpp = add_mod_u64(
            add_mod_u64(x, mul_mod_u64(self.dual_v, inv, p), p),
            mul_mod_u64(self.dual_u, inv2, p),
            p,
        );
        let dy = add_mod_u64(
            mul_mod_u64(self.dual_v, inv2, p),
            mul_mod_u64(add_mod_u64(self.dual_u, self.dual_u, p), inv3, p),
            p,
        );
        let ypp = mul_mod_u64(y, sub_mod_u64(1, dy, p), p);
        let xf = mul_mod_u64(xpp, self.inv9, p);
        let yf = mul_mod_u64(ypp, self.inv27, p);
        ops.fp_inv += 1;
        ops.fp_sqr += 1;
        ops.fp_mul += 8;
        FpPoint::Affine { x: xf, y: yf }
    }

    fn eval_roundtrip(&self, pt: FpPoint, ops: &mut OpCounter) -> FpPoint {
        let mid = self.eval_forward(pt, ops);
        self.eval_dual(mid, ops)
    }
}

/// Pure `F_p`-rational 5-isogeny (degree-2 kernel polynomial `h(x) = x^2 + s1*x + s2 in F_p[x]`) + dual.
#[derive(Clone, Copy, Debug)]
struct RationalIso5HalfFp {
    p: u64,
    s1: u64,
    s2: u64,
    /// `N_x(x) = nx[0] + nx[1]*x + nx[2]*x^2 + nx[3]*x^3` where `x' = x + N_x(x) / h(x)^2`.
    nx: [u64; 4],
    /// `N_y(x) = ny[0] + ... + ny[4]*x^4` where `y' = y * (1 - N_y(x) / h(x)^3)`.
    ny: [u64; 5],
    scale_x: u64,
    scale_y: u64,
}

impl RationalIso5HalfFp {
    fn from_velu_fpk(ctx: &FpkCtx, iso: &VeluIsoFpk) -> Option<Self> {
        debug_assert_eq!(iso.terms.len(), 2);
        let (ref x1, ref v1, ref u1) = iso.terms[0];
        let (ref x2, ref v2, ref u2) = iso.terms[1];
        // h(x) = (x - x1)(x - x2) = x^2 - (x1+x2)x + x1*x2
        let s1_k = ctx.neg(&ctx.add(x1, x2));
        let s2_k = ctx.mul(x1, x2);
        if !ctx.is_in_fp(&s1_k) || !ctx.is_in_fp(&s2_k) {
            return None;
        }
        // N_x(x) = v1*(x-x1)*(x-x2)^2 + u1*(x-x2)^2 + v2*(x-x2)*(x-x1)^2 + u2*(x-x1)^2
        let p1 = vec![ctx.neg(x1), ctx.embed_fp(1)]; // x - x1
        let p2 = vec![ctx.neg(x2), ctx.embed_fp(1)]; // x - x2
        let p1_2 = fpk_poly_mul(ctx, &p1, &p1);
        let p2_2 = fpk_poly_mul(ctx, &p2, &p2);
        let p1_3 = fpk_poly_mul(ctx, &p1_2, &p1);
        let p2_3 = fpk_poly_mul(ctx, &p2_2, &p2);

        let scale_poly = |poly: &[FpkElem], sc: &FpkElem| -> Vec<FpkElem> {
            poly.iter().map(|c| ctx.mul(c, sc)).collect()
        };
        let add_poly = |a: &[FpkElem], b: &[FpkElem]| -> Vec<FpkElem> {
            let n = a.len().max(b.len());
            let mut out = Vec::with_capacity(n);
            for i in 0..n {
                let av = if i < a.len() { a[i].clone() } else { ctx.zero() };
                let bv = if i < b.len() { b[i].clone() } else { ctx.zero() };
                out.push(ctx.add(&av, &bv));
            }
            out
        };

        let nx1 = scale_poly(&fpk_poly_mul(ctx, &p1, &p2_2), v1);
        let nx2 = scale_poly(&p2_2, u1);
        let nx3 = scale_poly(&fpk_poly_mul(ctx, &p2, &p1_2), v2);
        let nx4 = scale_poly(&p1_2, u2);
        let nx_k = add_poly(&add_poly(&nx1, &nx2), &add_poly(&nx3, &nx4));

        // N_y(x) = v1*(x-x1)*(x-x2)^3 + 2*u1*(x-x2)^3 + v2*(x-x2)*(x-x1)^3 + 2*u2*(x-x1)^3
        let ny1 = scale_poly(&fpk_poly_mul(ctx, &p1, &p2_3), v1);
        let ny2 = scale_poly(&p2_3, &ctx.scale(2, u1));
        let ny3 = scale_poly(&fpk_poly_mul(ctx, &p2, &p1_3), v2);
        let ny4 = scale_poly(&p1_3, &ctx.scale(2, u2));
        let ny_k = add_poly(&add_poly(&ny1, &ny2), &add_poly(&ny3, &ny4));

        let mut nx = [0u64; 4];
        for (i, coef) in nx_k.iter().enumerate() {
            if !ctx.is_in_fp(coef) {
                return None;
            }
            if i < 4 {
                nx[i] = coef.c[0];
            }
        }
        let mut ny = [0u64; 5];
        for (i, coef) in ny_k.iter().enumerate() {
            if !ctx.is_in_fp(coef) {
                return None;
            }
            if i < 5 {
                ny[i] = coef.c[0];
            }
        }
        Some(Self {
            p: ctx.p,
            s1: s1_k.c[0],
            s2: s2_k.c[0],
            nx,
            ny,
            scale_x: iso.scale_x.c[0],
            scale_y: iso.scale_y.c[0],
        })
    }

    fn eval(&self, pt: FpPoint, ops: &mut OpCounter) -> FpPoint {
        let FpPoint::Affine { x, y } = pt else {
            return FpPoint::Infinity;
        };
        let p = self.p;
        let x2 = mul_mod_u64(x, x, p);
        let h = add_mod_u64(add_mod_u64(x2, mul_mod_u64(self.s1, x, p), p), self.s2, p);
        let inv_h = inv_mod_u64(h, p).expect("prime order not in 5-kernel");
        let inv_h2 = mul_mod_u64(inv_h, inv_h, p);
        let inv_h3 = mul_mod_u64(inv_h2, inv_h, p);
        // Horner for N_x(x) and N_y(x)
        let nx_val = add_mod_u64(
            self.nx[0],
            mul_mod_u64(
                x,
                add_mod_u64(
                    self.nx[1],
                    mul_mod_u64(x, add_mod_u64(self.nx[2], mul_mod_u64(x, self.nx[3], p), p), p),
                    p,
                ),
                p,
            ),
            p,
        );
        let ny_val = add_mod_u64(
            self.ny[0],
            mul_mod_u64(
                x,
                add_mod_u64(
                    self.ny[1],
                    mul_mod_u64(
                        x,
                        add_mod_u64(
                            self.ny[2],
                            mul_mod_u64(
                                x,
                                add_mod_u64(self.ny[3], mul_mod_u64(x, self.ny[4], p), p),
                                p,
                            ),
                            p,
                        ),
                        p,
                    ),
                    p,
                ),
                p,
            ),
            p,
        );
        let xp = mul_mod_u64(
            add_mod_u64(x, mul_mod_u64(nx_val, inv_h2, p), p),
            self.scale_x,
            p,
        );
        let yp = mul_mod_u64(
            mul_mod_u64(y, sub_mod_u64(1, mul_mod_u64(ny_val, inv_h3, p), p), p),
            self.scale_y,
            p,
        );
        ops.fp_inv += 1;
        ops.fp_sqr += 2;
        ops.fp_mul += 13;
        FpPoint::Affine { x: xp, y: yp }
    }
}

#[derive(Clone, Copy, Debug)]
struct RationalIso5Fp {
    fwd: RationalIso5HalfFp,
    dual: RationalIso5HalfFp,
}

impl RationalIso5Fp {
    fn eval_roundtrip(&self, pt: FpPoint, ops: &mut OpCounter) -> FpPoint {
        let mid = self.fwd.eval(pt, ops);
        self.dual.eval(mid, ops)
    }
}

// ============================================================================
// Hecke-Correspondence-Augmented Batched `W = 16` Pollard Rho
// ============================================================================

/// Batched `W = 16` Pollard rho where `2` of the `16` partition branches apply an exact `F_p`-rational
/// degree-`ell` Hecke correspondence round-trip `hat{phi}(phi(R)) = [ell] R`, charging exact `ops30`.
fn solve_hecke_correspondence_rho_w16<F>(
    curve: &FpCurve,
    gen: FpPoint,
    target: FpPoint,
    ell: u64,
    roundtrip: F,
    setup_ops: OpCounter,
    walk_seed: u64,
) -> (u64, OpCounter, u64)
where
    F: Fn(FpPoint, &mut OpCounter) -> FpPoint,
{
    const W: usize = 16;
    const BRANCHES: usize = 16;
    const HECKE_BRANCHES: usize = 2;
    let n = curve.order;
    let p = curve.p;
    let mut ops = setup_ops;
    let mut rng = SplitMix64::new(walk_seed);

    let mut step_pts = [FpPoint::Infinity; BRANCHES];
    let mut step_a = [0u64; BRANCHES];
    let mut step_b = [0u64; BRANCHES];
    for i in 0..BRANCHES {
        let a = 1 + rng.next_range(n - 1);
        let b = 1 + rng.next_range(n - 1);
        step_a[i] = a;
        step_b[i] = b;
        let ap = curve.smul(a, gen, &mut ops);
        let bq = curve.smul(b, target, &mut ops);
        step_pts[i] = curve.add(ap, bq, &mut ops);
    }

    let mut lanes = [FpPoint::Infinity; W];
    let mut la = [0u64; W];
    let mut lb = [0u64; W];
    for i in 0..W {
        let a = 1 + rng.next_range(n - 1);
        let b = 1 + rng.next_range(n - 1);
        la[i] = a;
        lb[i] = b;
        let ap = curve.smul(a, gen, &mut ops);
        let bq = curve.smul(b, target, &mut ops);
        lanes[i] = curve.add(ap, bq, &mut ops);
    }

    let dp_mask: u64 = if n < 32_768 { 0x3 } else { 0x7 };
    let mut table: HashMap<(u64, u64), (u64, u64)> = HashMap::with_capacity(2048);
    let mut total_steps = 0u64;
    let max_rounds = (n as usize).max(2048) * 2;

    let mut denoms = Vec::with_capacity(W);
    let mut active_idx = Vec::with_capacity(W);
    let mut chosen_branch = [0usize; W];

    for _round in 0..max_rounds {
        denoms.clear();
        active_idx.clear();
        for i in 0..W {
            match lanes[i] {
                FpPoint::Infinity => {
                    let a = 1 + rng.next_range(n - 1);
                    let b = 1 + rng.next_range(n - 1);
                    la[i] = a;
                    lb[i] = b;
                    let ap = curve.smul(a, gen, &mut ops);
                    let bq = curve.smul(b, target, &mut ops);
                    lanes[i] = curve.add(ap, bq, &mut ops);
                }
                FpPoint::Affine { x, y } => {
                    if (x & dp_mask) == 0 {
                        if let Some(&(oa, ob)) = table.get(&(x, y)) {
                            let db = sub_mod_u64(ob, lb[i], n);
                            if db != 0 {
                                let da = sub_mod_u64(la[i], oa, n);
                                let inv_db = inv_mod_u64(db, n).expect("prime order N");
                                let sol = mul_mod_u64(da, inv_db, n);
                                return (sol, ops, total_steps);
                            }
                            let a = 1 + rng.next_range(n - 1);
                            let b = 1 + rng.next_range(n - 1);
                            la[i] = a;
                            lb[i] = b;
                            let ap = curve.smul(a, gen, &mut ops);
                            let bq = curve.smul(b, target, &mut ops);
                            lanes[i] = curve.add(ap, bq, &mut ops);
                            continue;
                        }
                        table.insert((x, y), (la[i], lb[i]));
                    }
                    let br = ((x ^ (x >> 4) ^ (y & 0xF)) as usize) & (BRANCHES - 1);
                    if br < HECKE_BRANCHES {
                        // Active Hecke correspondence branch: R <- hat{phi}(phi(R)) = [ell] R
                        lanes[i] = roundtrip(lanes[i], &mut ops);
                        la[i] = mul_mod_u64(la[i], ell, n);
                        lb[i] = mul_mod_u64(lb[i], ell, n);
                        ops.group_ops += 1;
                        total_steps += 1;
                    } else {
                        chosen_branch[i] = br;
                        if let FpPoint::Affine { x: sx, .. } = step_pts[br] {
                            if x != sx {
                                denoms.push(sub_mod_u64(sx, x, p));
                                active_idx.push(i);
                            } else {
                                lanes[i] = curve.add(lanes[i], step_pts[br], &mut ops);
                                la[i] = add_mod_u64(la[i], step_a[br], n);
                                lb[i] = add_mod_u64(lb[i], step_b[br], n);
                                total_steps += 1;
                            }
                        }
                    }
                }
            }
        }
        if !active_idx.is_empty() {
            let invs = batch_invert_mod_u64(&denoms, p, &mut ops).expect("distinct x");
            for (k, &i) in active_idx.iter().enumerate() {
                let br = chosen_branch[i];
                if let (
                    FpPoint::Affine { x: x1, y: y1 },
                    FpPoint::Affine { x: x2, y: y2 },
                ) = (lanes[i], step_pts[br])
                {
                    let num = sub_mod_u64(y2, y1, p);
                    let lam = mul_mod_u64(num, invs[k], p);
                    let lam2 = mul_mod_u64(lam, lam, p);
                    let x3 = sub_mod_u64(sub_mod_u64(lam2, x1, p), x2, p);
                    let y3 = sub_mod_u64(mul_mod_u64(lam, sub_mod_u64(x1, x3, p), p), y1, p);
                    ops.group_ops += 1;
                    ops.fp_sqr += 1;
                    ops.fp_mul += 2;
                    lanes[i] = FpPoint::Affine { x: x3, y: y3 };
                    la[i] = add_mod_u64(la[i], step_a[br], n);
                    lb[i] = add_mod_u64(lb[i], step_b[br], n);
                    total_steps += 1;
                }
            }
        }
    }
    panic!("Hecke correspondence rho exceeded bounded rounds");
}

// ============================================================================
// Panel 3 Audit Driver & Metrics
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel3EllSummary {
    pub ell: u64,
    pub curves: usize,
    pub isogenies_checked: usize,
    pub phi_ell_zero_matches: usize,
    pub phi_ell_checked: bool,
    pub dual_composition_matches: usize,
    pub hecke_trace_checks: usize,
    pub hecke_trace_matches: usize,
    pub expected_hecke_scalar: u64,
    pub intercurve_hom_checks: usize,
    pub intercurve_hom_matches: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3BenchRungRow {
    pub bits: u32,
    pub targets: usize,
    pub verified_direct: usize,
    pub verified_aa: usize,
    pub verified_transfer_l3: usize,
    pub verified_walk_l3: usize,
    pub verified_walk_l5: usize,
    pub aa_max_drift: u64,
    pub median_ops30_direct: u64,
    pub median_ops30_transfer_l3: u64,
    pub median_ops30_walk_l3: u64,
    pub median_ops30_walk_l5: u64,
    pub ratio_transfer_l3: f64,
    pub ratio_walk_l3: f64,
    pub ratio_walk_l5: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub curves_total: usize,
    pub isogenies_total: usize,
    pub phi2_zero_matches: usize,
    pub phi2_total: usize,
    pub phi3_zero_matches: usize,
    pub phi3_total: usize,
    pub dual_matches_total: usize,
    pub hecke_checks_total: usize,
    pub hecke_matches_total: usize,
    pub hecke_linearity_match_rate: f64,
    pub bench_total_solves: usize,
    pub bench_verified_solves: usize,
    pub bench_aa_max_drift: u64,
    pub min_transfer_vs_rho_ops30: f64,
    pub min_hecke_walk_vs_rho_ops30: f64,
    pub max_hecke_walk_vs_rho_ops30: f64,
    pub falsifier_triggered: bool,
    pub ell_summaries: Vec<Panel3EllSummary>,
    pub bench_rows: Vec<Panel3BenchRungRow>,
}

fn median_u64(vals: &[u64]) -> u64 {
    let mut s = vals.to_vec();
    s.sort_unstable();
    let mid = s.len() / 2;
    if s.len().is_multiple_of(2) {
        (s[mid - 1] + s[mid]) / 2
    } else {
        s[mid]
    }
}

fn sample_panel3_curves_for_rung(
    bits: u32,
    count: usize,
    rng: &mut SplitMix64,
) -> Vec<(FpCurve, FpPoint)> {
    let lo = (1u64 << (bits - 1)) + 1;
    let hi = (1u64 << bits) - 1;
    let mut out = Vec::with_capacity(count);
    let mut used_p = Vec::with_capacity(count);

    for _ in 0..600_000 {
        if out.len() >= count {
            break;
        }
        let span = hi - lo + 1;
        let cand_p = (lo + rng.next_range(span)) | 1;
        if cand_p < lo
            || cand_p > hi
            || cand_p % 15 != 1
            || !is_prime_u64(cand_p)
            || used_p.contains(&cand_p)
        {
            continue;
        }
        for _ in 0..96 {
            let a = 1 + rng.next_range(cand_p - 1);
            let b = 1 + rng.next_range(cand_p - 1);
            if let Some((curve, gen)) = certify_ordinary_prime_order(cand_p, a, b) {
                let trace_t = (cand_p as i64) + 1 - (curve.order as i64);
                if trace_t.rem_euclid(15) == 10 {
                    used_p.push(cand_p);
                    out.push((curve, gen));
                    break;
                }
            }
        }
    }
    assert_eq!(out.len(), count, "expected {count} mod-15 prime-order curves at {bits}b");
    out
}

/// Add two points in `E(F_{p^k})` (`y^2 = x^3 + a*x + b`).
fn fpk_ec_add(
    ctx: &FpkCtx,
    a: &FpkElem,
    p1: Option<(FpkElem, FpkElem)>,
    p2: Option<(FpkElem, FpkElem)>,
) -> Option<(FpkElem, FpkElem)> {
    let (x1, y1) = match p1 {
        None => return p2,
        Some(pt) => pt,
    };
    let (x2, y2) = match p2 {
        None => return Some((x1, y1)),
        Some(pt) => pt,
    };
    let lam = if x1 == x2 {
        if ctx.is_zero(&ctx.add(&y1, &y2)) {
            return None;
        }
        let num = ctx.add(&ctx.scale(3, &ctx.mul(&x1, &x1)), a);
        let den = ctx.inv(&ctx.add(&y1, &y1)).expect("2y unit in Fpk");
        ctx.mul(&num, &den)
    } else {
        let num = ctx.sub(&y2, &y1);
        let den = ctx.inv(&ctx.sub(&x2, &x1)).expect("x2-x1 unit in Fpk");
        ctx.mul(&num, &den)
    };
    let x3 = ctx.sub(&ctx.sub(&ctx.mul(&lam, &lam), &x1), &x2);
    let y3 = ctx.sub(&ctx.mul(&lam, &ctx.sub(&x1, &x3)), &y1);
    Some((x3, y3))
}

fn fpk_ec_smul(
    ctx: &FpkCtx,
    a: &FpkElem,
    mut k: u64,
    pt: Option<(FpkElem, FpkElem)>,
) -> Option<(FpkElem, FpkElem)> {
    let mut acc = None;
    let mut base = pt;
    for _ in 0..64 {
        if k == 0 {
            break;
        }
        if (k & 1) == 1 {
            acc = fpk_ec_add(ctx, a, acc, base.clone());
        }
        k >>= 1;
        if k > 0 {
            base = fpk_ec_add(ctx, a, base.clone(), base);
        }
    }
    acc
}

fn doubling_abscissa_fpk(ctx: &FpkCtx, a: &FpkElem, b: &FpkElem, x: &FpkElem) -> FpkElem {
    let x2 = ctx.mul(x, x);
    let x3 = ctx.mul(&x2, x);
    let x4 = ctx.mul(&x2, &x2);
    let a2 = ctx.mul(a, a);
    let num = ctx.add(
        &ctx.sub(
            &ctx.sub(&x4, &ctx.scale(2, &ctx.mul(a, &x2))),
            &ctx.scale(8, &ctx.mul(b, x)),
        ),
        &a2,
    );
    let den = ctx.scale(4, &ctx.add(&ctx.add(&x3, &ctx.mul(a, x)), b));
    ctx.mul(&num, &ctx.inv(&den).expect("nonzero y^2 for 5-torsion"))
}

struct CurveIsoAudit {
    iso3_fp: RationalIso3Fp,
    iso3_setup_ops: OpCounter,
    iso5_fp: RationalIso5Fp,
    iso5_setup_ops: OpCounter,
    phi2_ok: usize,
    dual2_ok: usize,
    hecke2_ok: usize,
    hom2_ok: usize,
    phi3_ok: usize,
    dual3_ok: usize,
    hecke3_ok: usize,
    hom3_ok: usize,
    dual5_ok: usize,
    hecke5_ok: usize,
    hom5_ok: usize,
}

fn audit_curve_all_ell(curve: &FpCurve, gen: FpPoint, rng: &mut SplitMix64) -> CurveIsoAudit {
    let p = curve.p;
    let n_order = curve.order;
    let mut dummy = OpCounter::default();
    let j_e_fp = curve.j_invariant();

    // Sample 8 nonzero scalars for Hecke linearity checks
    let mut scalars = [0u64; 8];
    for s in &mut scalars {
        *s = 1 + rng.next_range(n_order - 1);
    }

    // -------------------------------------------------------------------------
    // ell = 2: All 3 Velu 2-isogenies over F_{p^3} = F_p[t] / (t^3 + a*t + b)
    // -------------------------------------------------------------------------
    let ctx2 = FpkCtx::from_monic(p, &[curve.b, curve.a, 0, 1]);
    let a2 = ctx2.embed_fp(curve.a);
    let b2 = ctx2.embed_fp(curve.b);
    let j2 = ctx2.embed_fp(j_e_fp);
    let r0 = ctx2.generator();
    let r1 = ctx2.pow_u128(&r0, p as u128);
    let r2 = ctx2.pow_u128(&r1, p as u128);
    let roots2 = [r0, r1, r2];

    let mut isos2 = Vec::with_capacity(3);
    let mut duals2 = Vec::with_capacity(3);
    let mut phi2_ok = 0usize;
    let mut dual2_ok = 0usize;
    let mut hom2_ok = 0usize;

    let FpPoint::Affine { x: gx, y: gy } = gen else {
        panic!("generator affine");
    };
    let gen2_x = ctx2.embed_fp(gx);
    let gen2_y = ctx2.embed_fp(gy);
    let two_p = curve.smul(2, gen, &mut dummy);
    let FpPoint::Affine { x: x2p, y: y2p } = two_p else {
        panic!("[2]P affine");
    };

    for root in &roots2 {
        let phi = VeluIsoFpk::from_deg2(&ctx2, &a2, &b2, root);
        let j_cod = j_inv_fpk(&ctx2, &phi.a_cod, &phi.b_cod);
        if ctx2.is_zero(&eval_phi2_fpk(&ctx2, &j2, &j_cod)) {
            phi2_ok += 1;
        }
        // Dual kernel is -2 * root on E_i
        let dual_root = ctx2.neg(&ctx2.scale(2, root));
        let dual = VeluIsoFpk::from_deg2(&ctx2, &phi.a_cod, &phi.b_cod, &dual_root)
            .with_dual_scaling(&ctx2);
        let (mx, my) = phi.eval_pt(&ctx2, &gen2_x, &gen2_y);
        let (rx, ry) = dual.eval_pt(&ctx2, &mx, &my);
        if rx == ctx2.embed_fp(x2p) && ry == ctx2.embed_fp(y2p) {
            dual2_ok += 1;
        }
        // Check inter-curve homomorphism phi([k]P) == [k] phi(P) for first scalar
        let k0 = scalars[0];
        let FpPoint::Affine { x: kpx, y: kpy } = curve.smul(k0, gen, &mut dummy) else {
            panic!("affine");
        };
        let lhs_hom = phi.eval_pt(&ctx2, &ctx2.embed_fp(kpx), &ctx2.embed_fp(kpy));
        let rhs_hom = fpk_ec_smul(&ctx2, &phi.a_cod, k0, Some((mx, my))).expect("non-inf");
        if lhs_hom == rhs_hom {
            hom2_ok += 1;
        }
        isos2.push(phi);
        duals2.push(dual);
    }

    let mut hecke2_ok = 0usize;
    for &sc in &scalars {
        let pt = curve.smul(sc, gen, &mut dummy);
        let FpPoint::Affine { x: px, y: py } = pt else {
            panic!("affine");
        };
        let px2 = ctx2.embed_fp(px);
        let py2 = ctx2.embed_fp(py);
        let mut sum_pt = None;
        for (phi, dual) in isos2.iter().zip(duals2.iter()) {
            let (mx, my) = phi.eval_pt(&ctx2, &px2, &py2);
            let (rx, ry) = dual.eval_pt(&ctx2, &mx, &my);
            sum_pt = fpk_ec_add(&ctx2, &a2, sum_pt, Some((rx, ry)));
        }
        let expected = curve.smul(mul_mod_u64(6, sc, n_order), gen, &mut dummy);
        let FpPoint::Affine { x: ex, y: ey } = expected else {
            panic!("affine");
        };
        if sum_pt == Some((ctx2.embed_fp(ex), ctx2.embed_fp(ey))) {
            hecke2_ok += 1;
        }
    }

    // -------------------------------------------------------------------------
    // ell = 3: All 4 Velu 3-isogenies (1 or 4 over F_p + remaining 3 over F_{p^3})
    // -------------------------------------------------------------------------
    let mut iso3_setup_ops = OpCounter::default();
    let psi3 = psi3_poly_fp(curve.a, curve.b, p);
    let fp_roots3 = fp_poly_roots(&psi3, p, rng, &mut iso3_setup_ops);
    assert!(
        fp_roots3.len() == 1 || fp_roots3.len() == 4,
        "mod-15 curve must have 1 or 4 F_p-rational 3-isogenies, found {}",
        fp_roots3.len()
    );
    let iso3_fp = RationalIso3Fp::new(curve, fp_roots3[0], &mut iso3_setup_ops);

    let (ctx3, roots3) = if fp_roots3.len() == 4 {
        let c3 = FpkCtx::fp(p);
        let rs: Vec<FpkElem> = fp_roots3.iter().map(|&r| c3.embed_fp(r)).collect();
        (c3, rs)
    } else {
        // Divide psi3 by (x - r0) to get the irreducible monic cubic over F_p
        let r0 = fp_roots3[0];
        let (q_cubic, rem) = fp_poly_divmod(&psi3, &[neg_mod_u64(r0, p), 1], p);
        assert!(rem.is_empty());
        let monic_cubic = fp_poly_monic(q_cubic, p);
        let c3 = FpkCtx::from_monic(p, &monic_cubic);
        let t0 = c3.generator();
        let t1 = c3.pow_u128(&t0, p as u128);
        let t2 = c3.pow_u128(&t1, p as u128);
        let r0_elem = c3.embed_fp(r0);
        (c3, vec![r0_elem, t0, t1, t2])
    };

    let a3 = ctx3.embed_fp(curve.a);
    let b3 = ctx3.embed_fp(curve.b);
    let j3 = ctx3.embed_fp(j_e_fp);
    let gen3_x = ctx3.embed_fp(gx);
    let gen3_y = ctx3.embed_fp(gy);
    let FpPoint::Affine { x: x3p, y: y3p } = curve.smul(3, gen, &mut dummy) else {
        panic!("affine");
    };

    let mut isos3 = Vec::with_capacity(4);
    let mut duals3 = Vec::with_capacity(4);
    let mut phi3_ok = 0usize;
    let mut dual3_ok = 0usize;
    let mut hom3_ok = 0usize;

    for root in &roots3 {
        let phi = VeluIsoFpk::from_odd(&ctx3, 3, &a3, &b3, std::slice::from_ref(root));
        let j_cod = j_inv_fpk(&ctx3, &phi.a_cod, &phi.b_cod);
        if ctx3.is_zero(&eval_phi3_fpk(&ctx3, &j3, &j_cod)) {
            phi3_ok += 1;
        }
        let dual_root = ctx3.neg(&ctx3.scale(3, root));
        let dual = VeluIsoFpk::from_odd(&ctx3, 3, &phi.a_cod, &phi.b_cod, &[dual_root])
            .with_dual_scaling(&ctx3);
        let (mx, my) = phi.eval_pt(&ctx3, &gen3_x, &gen3_y);
        let (rx, ry) = dual.eval_pt(&ctx3, &mx, &my);
        if rx == ctx3.embed_fp(x3p) && ry == ctx3.embed_fp(y3p) {
            dual3_ok += 1;
        }
        let k0 = scalars[0];
        let FpPoint::Affine { x: kpx, y: kpy } = curve.smul(k0, gen, &mut dummy) else {
            panic!("affine");
        };
        let lhs_hom = phi.eval_pt(&ctx3, &ctx3.embed_fp(kpx), &ctx3.embed_fp(kpy));
        let rhs_hom = fpk_ec_smul(&ctx3, &phi.a_cod, k0, Some((mx, my))).expect("non-inf");
        if lhs_hom == rhs_hom {
            hom3_ok += 1;
        }
        isos3.push(phi);
        duals3.push(dual);
    }

    let mut hecke3_ok = 0usize;
    for &sc in &scalars {
        let FpPoint::Affine { x: px, y: py } = curve.smul(sc, gen, &mut dummy) else {
            panic!("affine");
        };
        let px3 = ctx3.embed_fp(px);
        let py3 = ctx3.embed_fp(py);
        let mut sum_pt = None;
        for (phi, dual) in isos3.iter().zip(duals3.iter()) {
            let (mx, my) = phi.eval_pt(&ctx3, &px3, &py3);
            let (rx, ry) = dual.eval_pt(&ctx3, &mx, &my);
            sum_pt = fpk_ec_add(&ctx3, &a3, sum_pt, Some((rx, ry)));
        }
        let FpPoint::Affine { x: ex, y: ey } =
            curve.smul(mul_mod_u64(12, sc, n_order), gen, &mut dummy)
        else {
            panic!("affine");
        };
        if sum_pt == Some((ctx3.embed_fp(ex), ctx3.embed_fp(ey))) {
            hecke3_ok += 1;
        }
    }

    // -------------------------------------------------------------------------
    // ell = 5: All 6 Velu 5-isogenies over F_{p^2} = F_p[u] / (u^2 - nonres)
    // -------------------------------------------------------------------------
    let mut iso5_setup_ops = OpCounter::default();
    let mut nonres = 2u64;
    for g in 2..p {
        if legendre_u64(g, p) == -1 {
            nonres = g;
            break;
        }
    }
    let ctx5 = FpkCtx::from_monic(p, &[neg_mod_u64(nonres, p), 0, 1]);
    let a5 = ctx5.embed_fp(curve.a);
    let b5 = ctx5.embed_fp(curve.b);
    let psi5_fp = psi5_poly_fp(curve.a, curve.b, p);
    let psi5_fpk: Vec<FpkElem> = psi5_fp.iter().map(|&c| ctx5.embed_fp(c)).collect();
    let roots5 = fpk_split_roots(&ctx5, &psi5_fpk, rng);
    assert_eq!(roots5.len(), 12, "psi_5 must split into 12 roots over F_{{p^2}}");

    // Charge F_p polynomial root-finding / factoring cost for degree-12 psi_5 setup
    let bits = 64 - p.leading_zeros() as u64;
    iso5_setup_ops.fp_mul += 12 * 12 * bits * 4;

    // Pair the 12 roots into 6 disjoint order-5 subgroups {x_1, x([2]Q_1)}
    let mut used = [false; 12];
    let mut pairs5: Vec<[FpkElem; 2]> = Vec::with_capacity(6);
    for i in 0..12 {
        if used[i] {
            continue;
        }
        let x_dbl = doubling_abscissa_fpk(&ctx5, &a5, &b5, &roots5[i]);
        let j = (0..12)
            .find(|&idx| idx != i && !used[idx] && roots5[idx] == x_dbl)
            .expect("doubling mate exists in psi_5 roots");
        used[i] = true;
        used[j] = true;
        pairs5.push([roots5[i].clone(), roots5[j].clone()]);
    }
    assert_eq!(pairs5.len(), 6);

    let gen5_x = ctx5.embed_fp(gx);
    let gen5_y = ctx5.embed_fp(gy);
    let FpPoint::Affine { x: x5p, y: y5p } = curve.smul(5, gen, &mut dummy) else {
        panic!("affine");
    };

    let mut isos5 = Vec::with_capacity(6);
    let mut duals5 = Vec::with_capacity(6);
    let mut dual5_ok = 0usize;
    let mut hom5_ok = 0usize;
    let mut rational_iso5_opt: Option<RationalIso5Fp> = None;

    for (i, pair) in pairs5.iter().enumerate() {
        let phi = VeluIsoFpk::from_odd(&ctx5, 5, &a5, &b5, pair);
        // Dual kernel is phi(K_j) for any j != i
        let other = &pairs5[(i + 1) % 6];
        let dual_k = [phi.eval_x(&ctx5, &other[0]), phi.eval_x(&ctx5, &other[1])];
        let dual = VeluIsoFpk::from_odd(&ctx5, 5, &phi.a_cod, &phi.b_cod, &dual_k)
            .with_dual_scaling(&ctx5);

        let (mx, my) = phi.eval_pt(&ctx5, &gen5_x, &gen5_y);
        let (rx, ry) = dual.eval_pt(&ctx5, &mx, &my);
        if rx == ctx5.embed_fp(x5p) && ry == ctx5.embed_fp(y5p) {
            dual5_ok += 1;
        }
        let k0 = scalars[0];
        let FpPoint::Affine { x: kpx, y: kpy } = curve.smul(k0, gen, &mut dummy) else {
            panic!("affine");
        };
        let lhs_hom = phi.eval_pt(&ctx5, &ctx5.embed_fp(kpx), &ctx5.embed_fp(kpy));
        let rhs_hom = fpk_ec_smul(&ctx5, &phi.a_cod, k0, Some((mx, my))).expect("non-inf");
        if lhs_hom == rhs_hom {
            hom5_ok += 1;
        }
        if rational_iso5_opt.is_none() {
            if let (Some(fwd), Some(du)) = (
                RationalIso5HalfFp::from_velu_fpk(&ctx5, &phi),
                RationalIso5HalfFp::from_velu_fpk(&ctx5, &dual),
            ) {
                rational_iso5_opt = Some(RationalIso5Fp { fwd, dual: du });
            }
        }
        isos5.push(phi);
        duals5.push(dual);
    }

    let iso5_fp = rational_iso5_opt.expect("mod-15 curve must have an F_p-rational 5-isogeny");
    // Sanity-check pure F_p rational 5-isogeny roundtrip matches [5]P
    let mut rt_chk_ops = OpCounter::default();
    assert_eq!(
        iso5_fp.eval_roundtrip(gen, &mut rt_chk_ops),
        FpPoint::Affine { x: x5p, y: y5p },
        "F_p rational 5-isogeny roundtrip must equal [5]P"
    );

    let mut hecke5_ok = 0usize;
    for &sc in &scalars {
        let FpPoint::Affine { x: px, y: py } = curve.smul(sc, gen, &mut dummy) else {
            panic!("affine");
        };
        let px5 = ctx5.embed_fp(px);
        let py5 = ctx5.embed_fp(py);
        let mut sum_pt = None;
        for (phi, dual) in isos5.iter().zip(duals5.iter()) {
            let (mx, my) = phi.eval_pt(&ctx5, &px5, &py5);
            let (rx, ry) = dual.eval_pt(&ctx5, &mx, &my);
            sum_pt = fpk_ec_add(&ctx5, &a5, sum_pt, Some((rx, ry)));
        }
        let FpPoint::Affine { x: ex, y: ey } =
            curve.smul(mul_mod_u64(30, sc, n_order), gen, &mut dummy)
        else {
            panic!("affine");
        };
        if sum_pt == Some((ctx5.embed_fp(ex), ctx5.embed_fp(ey))) {
            hecke5_ok += 1;
        }
    }

    CurveIsoAudit {
        iso3_fp,
        iso3_setup_ops,
        iso5_fp,
        iso5_setup_ops,
        phi2_ok,
        dual2_ok,
        hecke2_ok,
        hom2_ok,
        phi3_ok,
        dual3_ok,
        hecke3_ok,
        hom3_ok,
        dual5_ok,
        hecke5_ok,
        hom5_ok,
    }
}

#[cfg(test)]
pub fn smoke_test_single_mod15_curve() {
    let mut rng = SplitMix64::new(99991);
    let curves = sample_panel3_curves_for_rung(12, 1, &mut rng);
    let (curve, gen) = curves[0];
    let audit = audit_curve_all_ell(&curve, gen, &mut rng);
    assert_eq!(audit.phi2_ok, 3);
    assert_eq!(audit.dual2_ok, 3);
    assert_eq!(audit.hecke2_ok, 8);
    assert_eq!(audit.hom2_ok, 3);
    assert_eq!(audit.phi3_ok, 4);
    assert_eq!(audit.dual3_ok, 4);
    assert_eq!(audit.hecke3_ok, 8);
    assert_eq!(audit.hom3_ok, 4);
    assert_eq!(audit.dual5_ok, 6);
    assert_eq!(audit.hecke5_ok, 8);
    assert_eq!(audit.hom5_ok, 6);
    let mut dummy = OpCounter::default();
    let target = curve.smul(321 % curve.order, gen, &mut dummy);
    let (sol3, _, _) = solve_hecke_correspondence_rho_w16(
        &curve,
        gen,
        target,
        3,
        |pt, ops| audit.iso3_fp.eval_roundtrip(pt, ops),
        audit.iso3_setup_ops,
        12345,
    );
    assert_eq!(curve.smul(sol3, gen, &mut dummy), target);
    let (sol5, _, _) = solve_hecke_correspondence_rho_w16(
        &curve,
        gen,
        target,
        5,
        |pt, ops| audit.iso5_fp.eval_roundtrip(pt, ops),
        audit.iso5_setup_ops,
        12345,
    );
    assert_eq!(curve.smul(sol5, gen, &mut dummy), target);
}

pub fn run_panel3() -> Panel3Result {
    let mut rng_curve = SplitMix64::new(2026122571);
    let mut rng_check = SplitMix64::new(2026122572);
    let mut rng_targ = SplitMix64::new(2026122573);
    let mut dummy = OpCounter::default();

    let rungs = [12u32, 14, 16, 18];
    let mut curves_total = 0usize;
    let mut phi2_ok = 0usize;
    let mut dual2_ok = 0usize;
    let mut hecke2_ok = 0usize;
    let mut hom2_ok = 0usize;
    let mut phi3_ok = 0usize;
    let mut dual3_ok = 0usize;
    let mut hecke3_ok = 0usize;
    let mut hom3_ok = 0usize;
    let mut dual5_ok = 0usize;
    let mut hecke5_ok = 0usize;
    let mut hom5_ok = 0usize;

    let mut bench_rows = Vec::with_capacity(4);
    let mut bench_total_solves = 0usize;
    let mut bench_verified_solves = 0usize;
    let mut bench_aa_max_drift = 0u64;
    let mut min_transfer_ratio = f64::INFINITY;
    let mut min_walk_ratio = f64::INFINITY;
    let mut max_walk_ratio = 0.0f64;

    for &bits in &rungs {
        let curves = sample_panel3_curves_for_rung(bits, 12, &mut rng_curve);
        let mut ops_direct = Vec::with_capacity(32);
        let mut ops_transfer_l3 = Vec::with_capacity(32);
        let mut ops_walk_l3 = Vec::with_capacity(32);
        let mut ops_walk_l5 = Vec::with_capacity(32);
        let mut v_direct = 0usize;
        let mut v_aa = 0usize;
        let mut v_transfer_l3 = 0usize;
        let mut v_walk_l3 = 0usize;
        let mut v_walk_l5 = 0usize;
        let mut rung_aa_drift = 0u64;

        for (c_idx, (curve, gen)) in curves.iter().enumerate() {
            curves_total += 1;
            let audit = audit_curve_all_ell(curve, *gen, &mut rng_check);
            phi2_ok += audit.phi2_ok;
            dual2_ok += audit.dual2_ok;
            hecke2_ok += audit.hecke2_ok;
            hom2_ok += audit.hom2_ok;
            phi3_ok += audit.phi3_ok;
            dual3_ok += audit.dual3_ok;
            hecke3_ok += audit.hecke3_ok;
            hom3_ok += audit.hom3_ok;
            dual5_ok += audit.dual5_ok;
            hecke5_ok += audit.hecke5_ok;
            hom5_ok += audit.hom5_ok;

            // Matched E2E ECDLP benchmark on first 4 curves per rung x 8 targets = 32 targets/rung
            if c_idx < 4 {
                for t_idx in 0..8usize {
                    let x_secret = 1 + rng_targ.next_range(curve.order - 1);
                    let target = curve.smul(x_secret, *gen, &mut dummy);
                    let wseed = 2026122574u64
                        ^ ((bits as u64) << 32)
                        ^ ((c_idx as u64) << 16)
                        ^ (t_idx as u64);

                    // Arm 1: direct cold W=16 Pollard rho
                    let (sol1, op1, _s1) =
                        solve_cyclefree_pollard_rho_w16(curve, *gen, target, wseed);
                    bench_total_solves += 1;
                    if curve.smul(sol1, *gen, &mut dummy) == target {
                        v_direct += 1;
                        bench_verified_solves += 1;
                    }
                    ops_direct.push(op1.ops30());

                    // Arm 2: A/A replay control
                    let (sol_aa, op_aa, _s_aa) =
                        solve_cyclefree_pollard_rho_w16(curve, *gen, target, wseed);
                    bench_total_solves += 1;
                    if curve.smul(sol_aa, *gen, &mut dummy) == target {
                        v_aa += 1;
                        bench_verified_solves += 1;
                    }
                    let drift = op1.ops30().abs_diff(op_aa.ops30());
                    rung_aa_drift = rung_aa_drift.max(drift);
                    bench_aa_max_drift = bench_aa_max_drift.max(drift);

                    // Arm 3: Isogeny transfer via F_p-rational 3-isogeny + matched W=16 rho on E'
                    let mut tr_ops = audit.iso3_setup_ops;
                    let p_iso = audit.iso3_fp.eval_forward(*gen, &mut tr_ops);
                    let q_iso = audit.iso3_fp.eval_forward(target, &mut tr_ops);
                    let (sol3, op3, _s3) = solve_cyclefree_pollard_rho_w16(
                        &audit.iso3_fp.cod_curve,
                        p_iso,
                        q_iso,
                        wseed,
                    );
                    let tot_tr = tr_ops.ops30() + op3.ops30();
                    bench_total_solves += 1;
                    if curve.smul(sol3, *gen, &mut dummy) == target {
                        v_transfer_l3 += 1;
                        bench_verified_solves += 1;
                    }
                    ops_transfer_l3.push(tot_tr);

                    // Arm 4: Hecke-correspondence-augmented walk (ell = 3, 2/16 branches apply hat{phi}(phi(R)))
                    let (sol4, op4, _s4) = solve_hecke_correspondence_rho_w16(
                        curve,
                        *gen,
                        target,
                        3,
                        |pt, ops| audit.iso3_fp.eval_roundtrip(pt, ops),
                        audit.iso3_setup_ops,
                        wseed,
                    );
                    bench_total_solves += 1;
                    if curve.smul(sol4, *gen, &mut dummy) == target {
                        v_walk_l3 += 1;
                        bench_verified_solves += 1;
                    }
                    ops_walk_l3.push(op4.ops30());

                    // Arm 5: Hecke-correspondence-augmented walk (ell = 5, 2/16 branches apply hat{phi}(phi(R)))
                    let (sol5, op5, _s5) = solve_hecke_correspondence_rho_w16(
                        curve,
                        *gen,
                        target,
                        5,
                        |pt, ops| audit.iso5_fp.eval_roundtrip(pt, ops),
                        audit.iso5_setup_ops,
                        wseed,
                    );
                    bench_total_solves += 1;
                    if curve.smul(sol5, *gen, &mut dummy) == target {
                        v_walk_l5 += 1;
                        bench_verified_solves += 1;
                    }
                    ops_walk_l5.push(op5.ops30());
                }
            }
        }

        let med_dir = median_u64(&ops_direct);
        let med_tr3 = median_u64(&ops_transfer_l3);
        let med_wk3 = median_u64(&ops_walk_l3);
        let med_wk5 = median_u64(&ops_walk_l5);
        let r_tr3 = (med_tr3 as f64) / (med_dir as f64);
        let r_wk3 = (med_wk3 as f64) / (med_dir as f64);
        let r_wk5 = (med_wk5 as f64) / (med_dir as f64);

        min_transfer_ratio = min_transfer_ratio.min(r_tr3);
        min_walk_ratio = min_walk_ratio.min(r_wk3).min(r_wk5);
        max_walk_ratio = max_walk_ratio.max(r_wk3).max(r_wk5);

        bench_rows.push(Panel3BenchRungRow {
            bits,
            targets: 32,
            verified_direct: v_direct,
            verified_aa: v_aa,
            verified_transfer_l3: v_transfer_l3,
            verified_walk_l3: v_walk_l3,
            verified_walk_l5: v_walk_l5,
            aa_max_drift: rung_aa_drift,
            median_ops30_direct: med_dir,
            median_ops30_transfer_l3: med_tr3,
            median_ops30_walk_l3: med_wk3,
            median_ops30_walk_l5: med_wk5,
            ratio_transfer_l3: r_tr3,
            ratio_walk_l3: r_wk3,
            ratio_walk_l5: r_wk5,
        });
    }

    let phi2_total = curves_total * 3;
    let phi3_total = curves_total * 4;
    let iso5_total = curves_total * 6;
    let isogenies_total = phi2_total + phi3_total + iso5_total;
    let dual_matches_total = dual2_ok + dual3_ok + dual5_ok;
    let hecke_checks_per_ell = curves_total * 8;
    let hecke_checks_total = hecke_checks_per_ell * 3;
    let hecke_matches_total = hecke2_ok + hecke3_ok + hecke5_ok;
    let hecke_linearity_match_rate = (hecke_matches_total as f64) / (hecke_checks_total as f64);

    let ell_summaries = vec![
        Panel3EllSummary {
            ell: 2,
            curves: curves_total,
            isogenies_checked: phi2_total,
            phi_ell_zero_matches: phi2_ok,
            phi_ell_checked: true,
            dual_composition_matches: dual2_ok,
            hecke_trace_checks: hecke_checks_per_ell,
            hecke_trace_matches: hecke2_ok,
            expected_hecke_scalar: 6,
            intercurve_hom_checks: phi2_total,
            intercurve_hom_matches: hom2_ok,
        },
        Panel3EllSummary {
            ell: 3,
            curves: curves_total,
            isogenies_checked: phi3_total,
            phi_ell_zero_matches: phi3_ok,
            phi_ell_checked: true,
            dual_composition_matches: dual3_ok,
            hecke_trace_checks: hecke_checks_per_ell,
            hecke_trace_matches: hecke3_ok,
            expected_hecke_scalar: 12,
            intercurve_hom_checks: phi3_total,
            intercurve_hom_matches: hom3_ok,
        },
        Panel3EllSummary {
            ell: 5,
            curves: curves_total,
            isogenies_checked: iso5_total,
            phi_ell_zero_matches: 0,
            phi_ell_checked: false,
            dual_composition_matches: dual5_ok,
            hecke_trace_checks: hecke_checks_per_ell,
            hecke_trace_matches: hecke5_ok,
            expected_hecke_scalar: 30,
            intercurve_hom_checks: iso5_total,
            intercurve_hom_matches: hom5_ok,
        },
    ];

    let falsifier_triggered = phi2_ok != phi2_total
        || phi3_ok != phi3_total
        || dual_matches_total != isogenies_total
        || hecke_matches_total != hecke_checks_total
        || (hom2_ok + hom3_ok + hom5_ok) != isogenies_total
        || bench_verified_solves != bench_total_solves
        || bench_aa_max_drift != 0
        || min_transfer_ratio <= 1.0
        || min_walk_ratio <= 1.0;

    Panel3Result {
        curves_total,
        isogenies_total,
        phi2_zero_matches: phi2_ok,
        phi2_total,
        phi3_zero_matches: phi3_ok,
        phi3_total,
        dual_matches_total,
        hecke_checks_total,
        hecke_matches_total,
        hecke_linearity_match_rate,
        bench_total_solves,
        bench_verified_solves,
        bench_aa_max_drift,
        min_transfer_vs_rho_ops30: min_transfer_ratio,
        min_hecke_walk_vs_rho_ops30: min_walk_ratio,
        max_hecke_walk_vs_rho_ops30: max_walk_ratio,
        falsifier_triggered,
        ell_summaries,
        bench_rows,
    }
}
