#![forbid(unsafe_code)]

use crate::ec::{
    embedding_degree_bounded, mod_add, mod_inv, mod_mul, mod_sub, CurveInstance, EcPoint,
};
use crate::prng::SplitMix64;
use std::collections::HashMap;

// =============================================================================
// I5: Explicit Smart-Satoh-Araki-Semaev p-Adic Lift Detector (Class A)
// =============================================================================

#[inline]
fn add_p2(a: u64, b: u64, p2: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (p2 as u128)) as u64
}

#[inline]
fn sub_p2(a: u64, b: u64, p2: u64) -> u64 {
    if a >= b { a - b } else { p2 - b + a }
}

#[inline]
fn mul_p2(a: u64, b: u64, p2: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p2 as u128)) as u64
}

/// Affine point addition on E_tilde over Z / p^2 Z; returns None if denominator is divisible by p.
fn ec_add_p2(
    p1: Option<(u64, u64)>,
    p2_pt: Option<(u64, u64)>,
    a: u64,
    p2: u64,
) -> Option<Option<(u64, u64)>> {
    match (p1, p2_pt) {
        (None, q) | (q, None) => Some(q),
        (Some((x1, y1)), Some((x2, y2))) => {
            if x1 == x2 && y1 == y2 {
                let num = add_p2(mul_p2(3, mul_p2(x1, x1, p2), p2), a, p2);
                let den = add_p2(y1, y1, p2);
                let inv = mod_inv(den, p2)?;
                let lam = mul_p2(num, inv, p2);
                let x3 = sub_p2(sub_p2(mul_p2(lam, lam, p2), x1, p2), x2, p2);
                let y3 = sub_p2(mul_p2(lam, sub_p2(x1, x3, p2), p2), y1, p2);
                Some(Some((x3, y3)))
            } else {
                let num = sub_p2(y2, y1, p2);
                let den = sub_p2(x2, x1, p2);
                let inv = mod_inv(den, p2)?;
                let lam = mul_p2(num, inv, p2);
                let x3 = sub_p2(sub_p2(mul_p2(lam, lam, p2), x1, p2), x2, p2);
                let y3 = sub_p2(mul_p2(lam, sub_p2(x1, x3, p2), p2), y1, p2);
                Some(Some((x3, y3)))
            }
        }
    }
}

fn ec_mul_p2(mut pt: (u64, u64), mut k: u64, a: u64, p2: u64) -> Option<(u64, u64)> {
    let mut acc: Option<(u64, u64)> = None;
    let mut base: Option<(u64, u64)> = Some(pt);
    while k > 0 {
        if k & 1 == 1 {
            acc = ec_add_p2(acc, base, a, p2)?;
        }
        k >>= 1;
        if k > 0 {
            let next = ec_add_p2(base, base, a, p2)?;
            pt = next?;
            base = Some(pt);
        }
    }
    acc
}

/// Hensel-lift (x0, y0) in E(F_p) to E_tilde(Z / p^2 Z): y^2 = x^3 + A x + B mod p^2.
fn hensel_lift_point(x0: u64, y0: u64, a_lift: u64, b_lift: u64, p: u64) -> Option<(u64, u64)> {
    let p2 = p * p;
    let x2 = mul_p2(x0, x0, p2);
    let x3 = mul_p2(x2, x0, p2);
    let rhs = add_p2(add_p2(x3, mul_p2(a_lift, x0, p2), p2), b_lift, p2);
    let y2 = mul_p2(y0, y0, p2);
    let diff = sub_p2(rhs, y2, p2);
    if !diff.is_multiple_of(p) {
        return None;
    }
    let inv2y = mod_inv(add_p2(y0, y0, p2), p2)?;
    let dy = mul_p2(diff, inv2y, p2);
    let y_tilde = add_p2(y0, dy, p2);
    debug_assert_eq!(mul_p2(y_tilde, y_tilde, p2), rhs);
    Some((x0, y_tilde))
}

/// Formal-group logarithm psi(P) = ((x([p-1]P~) - x(P~)) / p) * (y([p-1]P~) - y(P~))^{-1} mod p.
fn smart_formal_log(
    pt: EcPoint,
    a_lift: u64,
    b_lift: u64,
    p: u64,
) -> Option<u64> {
    let EcPoint::Affine(x0, y0) = pt else {
        return None;
    };
    let p2 = p * p;
    let pt_lift = hensel_lift_point(x0, y0, a_lift, b_lift, p)?;
    let (x1, y1) = ec_mul_p2(pt_lift, p - 1, a_lift, p2)?;
    let dx = sub_p2(x1, pt_lift.0, p2);
    if !dx.is_multiple_of(p) {
        return None;
    }
    let dx_div_p = (dx / p) % p;
    let dy = sub_p2(y1, pt_lift.1, p2) % p;
    let inv_dy = mod_inv(dy, p)?;
    Some(mod_mul(dx_div_p, inv_dy, p))
}

#[derive(Clone, Debug)]
pub struct SmartDetection {
    pub detected: bool,
    pub solved_verified: bool,
}

/// Run I5 (Smart p-adic lift detector & live ECDLP solver) on any curve.
pub fn run_i5_smart(curve: &CurveInstance, rng: &mut SplitMix64) -> SmartDetection {
    let secret_k = 2 + rng.gen_range(curve.n - 3);
    let q_pt = curve.mul(curve.gen, secret_k);
    // Anomalous condition check: [p]P == O on E(F_p)
    if curve.mul(curve.gen, curve.p) != EcPoint::Infinity {
        return SmartDetection {
            detected: false,
            solved_verified: false,
        };
    }
    // Lift to Z / p^2 Z (retry B + r*p if canonical lift yields psi(P) == 0)
    let p = curve.p;
    let p2 = p * p;
    for r in 0..8u64 {
        let a_lift = curve.a;
        let b_lift = add_p2(curve.b, r * p, p2);
        let Some(psi_p) = smart_formal_log(curve.gen, a_lift, b_lift, p) else {
            continue;
        };
        if psi_p == 0 {
            continue;
        }
        let Some(psi_q) = smart_formal_log(q_pt, a_lift, b_lift, p) else {
            continue;
        };
        let inv_psi_p = mod_inv(psi_p, p).expect("psi_p != 0");
        let k_rec = mod_mul(psi_q, inv_psi_p, p);
        let ok = k_rec == secret_k && curve.mul(curve.gen, k_rec) == q_pt;
        return SmartDetection {
            detected: true,
            solved_verified: ok,
        };
    }
    SmartDetection {
        detected: true,
        solved_verified: false,
    }
}

// =============================================================================
// I6: Explicit MOV / Frey-Ruck Miller-Tate Pairing Detector in F_{p^k}^* (Class B)
// =============================================================================

/// Extension field F_{p^k} = F_p[u] / (f(u)) for k in {3, 4, 6}.
#[derive(Clone, Debug)]
struct FpkCtx {
    p: u64,
    k: usize,
    /// Monic irreducible polynomial f(u) = u^k + sum_{i=0}^{k-1} mod_poly[i] u^i
    mod_poly: [u64; 6],
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct Fpk {
    c: [u64; 6],
}

impl Fpk {
    fn zero() -> Self {
        Self { c: [0; 6] }
    }
    fn one() -> Self {
        Self {
            c: [1, 0, 0, 0, 0, 0],
        }
    }
    fn from_fp(x: u64) -> Self {
        Self {
            c: [x, 0, 0, 0, 0, 0],
        }
    }
    fn is_zero(&self, k: usize) -> bool {
        self.c[..k].iter().all(|&v| v == 0)
    }
    fn is_in_fp(&self, k: usize) -> bool {
        self.c[1..k].iter().all(|&v| v == 0)
    }
}

impl FpkCtx {
    fn add(&self, a: Fpk, b: Fpk) -> Fpk {
        let mut r = Fpk::zero();
        for i in 0..self.k {
            r.c[i] = mod_add(a.c[i], b.c[i], self.p);
        }
        r
    }

    fn sub(&self, a: Fpk, b: Fpk) -> Fpk {
        let mut r = Fpk::zero();
        for i in 0..self.k {
            r.c[i] = mod_sub(a.c[i], b.c[i], self.p);
        }
        r
    }

    fn scale(&self, a: Fpk, s: u64) -> Fpk {
        let mut r = Fpk::zero();
        for i in 0..self.k {
            r.c[i] = mod_mul(a.c[i], s, self.p);
        }
        r
    }

    fn mul(&self, a: Fpk, b: Fpk) -> Fpk {
        let k = self.k;
        let p = self.p;
        let mut prod = [0u64; 12];
        for i in 0..k {
            if a.c[i] == 0 {
                continue;
            }
            for j in 0..k {
                if b.c[j] == 0 {
                    continue;
                }
                prod[i + j] = mod_add(prod[i + j], mod_mul(a.c[i], b.c[j], p), p);
            }
        }
        for deg in (k..(2 * k - 1)).rev() {
            let coef = prod[deg];
            if coef == 0 {
                continue;
            }
            prod[deg] = 0;
            for i in 0..k {
                if self.mod_poly[i] != 0 {
                    let sub_v = mod_mul(coef, self.mod_poly[i], p);
                    prod[deg - k + i] = mod_sub(prod[deg - k + i], sub_v, p);
                }
            }
        }
        let mut r = Fpk::zero();
        r.c[..k].copy_from_slice(&prod[..k]);
        r
    }

    fn pow_u128(&self, mut base: Fpk, mut exp: u128) -> Fpk {
        let mut res = Fpk::one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        res
    }

    fn inv(&self, a: Fpk) -> Option<Fpk> {
        if a.is_zero(self.k) {
            return None;
        }
        // Extended Euclidean algorithm in F_p[u]
        let p = self.p;
        let mut r0 = vec![0u64; self.k + 1];
        r0[..self.k].copy_from_slice(&self.mod_poly[..self.k]);
        r0[self.k] = 1;
        let mut r1 = a.c[..self.k].to_vec();
        poly_trim(&mut r1);
        let mut t0 = vec![0u64];
        let mut t1 = vec![1u64];
        while !r1.is_empty() && !(r1.len() == 1 && r1[0] == 0) {
            let (q, rem) = poly_divmod(&r0, &r1, p);
            let q_t1 = poly_mul(&q, &t1, p);
            let t2 = poly_sub(&t0, &q_t1, p);
            r0 = r1;
            r1 = rem;
            t0 = t1;
            t1 = t2;
        }
        if r0.len() != 1 || r0[0] == 0 {
            return None;
        }
        let inv_c = mod_inv(r0[0], p)?;
        let mut res = Fpk::zero();
        for (i, &v) in t0.iter().enumerate() {
            if i < self.k {
                res.c[i] = mod_mul(v, inv_c, p);
            }
        }
        Some(res)
    }

    fn order_u128(&self) -> u128 {
        (self.p as u128).pow(self.k as u32)
    }

    /// Square root in F_{p^k} via Tonelli-Shanks over F_{p^k}^* (exact u128 arithmetic).
    fn sqrt(&self, n: Fpk, rng: &mut SplitMix64) -> Option<Fpk> {
        if n.is_zero(self.k) {
            return Some(Fpk::zero());
        }
        let q_ord = self.order_u128();
        let half = (q_ord - 1) / 2;
        if self.pow_u128(n, half) != Fpk::one() {
            return None;
        }
        if q_ord % 4 == 3 {
            return Some(self.pow_u128(n, (q_ord + 1) / 4));
        }
        let mut q = q_ord - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        let neg_one = Fpk::from_fp(self.p - 1);
        let z = loop {
            let mut cand = Fpk::zero();
            for i in 0..self.k {
                cand.c[i] = rng.gen_range(self.p);
            }
            if !cand.is_zero(self.k) && self.pow_u128(cand, half) == neg_one {
                break cand;
            }
        };
        let mut m = s;
        let mut c = self.pow_u128(z, q);
        let mut t = self.pow_u128(n, q);
        let mut r = self.pow_u128(n, q.div_ceil(2));
        while t != Fpk::one() {
            let mut i = 1u32;
            let mut tt = self.mul(t, t);
            while tt != Fpk::one() {
                tt = self.mul(tt, tt);
                i += 1;
            }
            let b = self.pow_u128(c, 1u128 << (m - i - 1));
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        debug_assert_eq!(self.mul(r, r), n);
        Some(r)
    }

    /// Deterministically construct an irreducible degree-k polynomial over F_p via Rabin test.
    fn construct(p: u64, k: usize) -> Self {
        let mut u_elem = Fpk::zero();
        u_elem.c[1] = 1;
        let prime_divs: Vec<usize> = match k {
            3 => vec![1],
            4 => vec![2],
            6 => vec![2, 3],
            _ => panic!("unsupported k={}", k),
        };
        for c0 in 1..p {
            for c1 in [0u64, 1, 2, 3] {
                let mut mp = [0u64; 6];
                mp[0] = c0;
                mp[1] = c1;
                let ctx = Self { p, k, mod_poly: mp };
                // Check u^{p^k} == u mod f
                let mut up = u_elem;
                for _ in 0..k {
                    up = ctx.pow_u128(up, p as u128);
                }
                if up != u_elem {
                    continue;
                }
                // Check gcd(u^{p^d} - u, f) == 1 for each maximal divisor d of k
                let mut irred = true;
                for &d in &prime_divs {
                    let mut upd = u_elem;
                    for _ in 0..d {
                        upd = ctx.pow_u128(upd, p as u128);
                    }
                    let diff = ctx.sub(upd, u_elem);
                    if ctx.inv(diff).is_none() {
                        irred = false;
                        break;
                    }
                }
                if irred {
                    return ctx;
                }
            }
        }
        panic!("failed to construct irreducible polynomial for p={} k={}", p, k);
    }
}

fn poly_trim(v: &mut Vec<u64>) {
    while v.len() > 1 && *v.last().unwrap() == 0 {
        v.pop();
    }
    if v.len() == 1 && v[0] == 0 {
        v.clear();
    }
}

fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut r = vec![0u64; n];
    for i in 0..n {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        r[i] = mod_sub(av, bv, p);
    }
    poly_trim(&mut r);
    r
}

fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut r = vec![0u64; a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        if av == 0 {
            continue;
        }
        for (j, &bv) in b.iter().enumerate() {
            r[i + j] = mod_add(r[i + j], mod_mul(av, bv, p), p);
        }
    }
    poly_trim(&mut r);
    r
}

fn poly_divmod(a: &[u64], b: &[u64], p: u64) -> (Vec<u64>, Vec<u64>) {
    let mut rem = a.to_vec();
    poly_trim(&mut rem);
    let mut b_tr = b.to_vec();
    poly_trim(&mut b_tr);
    let db = b_tr.len() - 1;
    let inv_lc = mod_inv(b_tr[db], p).expect("nonzero leading coef");
    if rem.len() < b_tr.len() {
        return (Vec::new(), rem);
    }
    let mut q = vec![0u64; rem.len() - b_tr.len() + 1];
    while rem.len() >= b_tr.len() {
        let shift = rem.len() - b_tr.len();
        let coef = mod_mul(*rem.last().unwrap(), inv_lc, p);
        q[shift] = coef;
        for i in 0..b_tr.len() {
            let sub_v = mod_mul(coef, b_tr[i], p);
            rem[shift + i] = mod_sub(rem[shift + i], sub_v, p);
        }
        poly_trim(&mut rem);
    }
    poly_trim(&mut q);
    (q, rem)
}

/// Exact Miller's algorithm + reduced Tate pairing e_N(P, R) = f_{N, P}(R)^{(p^k - 1)/N} in F_{p^k}^*.
fn reduced_tate_pairing(
    curve: &CurveInstance,
    ctx: &FpkCtx,
    p_pt: EcPoint,
    r_x: Fpk,
    r_y: Fpk,
) -> Option<Fpk> {
    let EcPoint::Affine(px, py) = p_pt else {
        return Some(Fpk::one());
    };
    let n = curve.n;
    let p = curve.p;
    let bit_len = 64 - n.leading_zeros();
    let mut t_pt = p_pt;
    let mut num_f = Fpk::one();
    let mut den_f = Fpk::one();

    for bit_idx in (0..(bit_len - 1)).rev() {
        // Doubling step: T -> 2T
        let EcPoint::Affine(tx, ty) = t_pt else {
            return None;
        };
        let lam = mod_mul(
            mod_add(mod_mul(3, mod_mul(tx, tx, p), p), curve.a, p),
            mod_inv(mod_add(ty, ty, p), p)?,
            p,
        );
        let t2_x = mod_sub(mod_sub(mod_mul(lam, lam, p), tx, p), tx, p);
        let t2_y = mod_sub(mod_mul(lam, mod_sub(tx, t2_x, p), p), ty, p);
        // Line l_{T,T}(R) = (y_R - ty) - lam * (x_R - tx)
        let l_val = ctx.sub(
            ctx.sub(r_y, Fpk::from_fp(ty)),
            ctx.scale(ctx.sub(r_x, Fpk::from_fp(tx)), lam),
        );
        let v_val = ctx.sub(r_x, Fpk::from_fp(t2_x));
        num_f = ctx.mul(ctx.mul(num_f, num_f), l_val);
        den_f = ctx.mul(ctx.mul(den_f, den_f), v_val);
        t_pt = EcPoint::Affine(t2_x, t2_y);

        if (n >> bit_idx) & 1 == 1 {
            let EcPoint::Affine(tx2, ty2) = t_pt else {
                return None;
            };
            if tx2 == px && mod_add(ty2, py, p) == 0 {
                // Final vertical chord T + P = O: line is x_R - tx2, v = 1
                let l_vert = ctx.sub(r_x, Fpk::from_fp(tx2));
                num_f = ctx.mul(num_f, l_vert);
                t_pt = EcPoint::Infinity;
            } else {
                let lam_a = mod_mul(mod_sub(py, ty2, p), mod_inv(mod_sub(px, tx2, p), p)?, p);
                let nx = mod_sub(mod_sub(mod_mul(lam_a, lam_a, p), tx2, p), px, p);
                let ny = mod_sub(mod_mul(lam_a, mod_sub(tx2, nx, p), p), ty2, p);
                let l_add = ctx.sub(
                    ctx.sub(r_y, Fpk::from_fp(ty2)),
                    ctx.scale(ctx.sub(r_x, Fpk::from_fp(tx2)), lam_a),
                );
                let v_add = ctx.sub(r_x, Fpk::from_fp(nx));
                num_f = ctx.mul(num_f, l_add);
                den_f = ctx.mul(den_f, v_add);
                t_pt = EcPoint::Affine(nx, ny);
            }
        }
    }
    assert_eq!(t_pt, EcPoint::Infinity, "Miller loop must end at Infinity");
    let inv_den = ctx.inv(den_f)?;
    let f_val = ctx.mul(num_f, inv_den);
    let final_exp = (ctx.order_u128() - 1) / (n as u128);
    Some(ctx.pow_u128(f_val, final_exp))
}

/// Live BSGS inside <g> subset F_{p^k}^* of prime order N to recover exact k_rec.
fn bsgs_fpk(ctx: &FpkCtx, g: Fpk, h: Fpk, n: u64) -> Option<u64> {
    let m = (n as f64).sqrt().ceil() as u64 + 1;
    let mut table: HashMap<Fpk, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Fpk::one();
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = ctx.mul(cur, g);
    }
    let g_inv = ctx.inv(g)?;
    let step = ctx.pow_u128(g_inv, m as u128);
    let mut gamma = h;
    for i in 0..=m {
        if let Some(&j) = table.get(&gamma) {
            let cand = i * m + j;
            if cand < n {
                return Some(cand);
            }
        }
        gamma = ctx.mul(gamma, step);
    }
    None
}

#[derive(Clone, Debug)]
pub struct MovDetection {
    pub detected: bool,
    pub embedding_k: Option<u32>,
    pub bilinear_verified: bool,
    pub ecdlp_recovered_verified: bool,
}

/// Run I6 (MOV / Frey-Ruck Miller-Tate pairing detector) on any curve.
pub fn run_i6_mov_tate(curve: &CurveInstance, rng: &mut SplitMix64) -> MovDetection {
    let secret_k = 2 + rng.gen_range(curve.n - 3);
    let q_pt = curve.mul(curve.gen, secret_k);
    // Check small embedding degree k in {2, 3, 4, 6} (gcd(p, n) == 1)
    let Some(k) = embedding_degree_bounded(curve.p, curve.n, 6) else {
        return MovDetection {
            detected: false,
            embedding_k: None,
            bilinear_verified: false,
            ecdlp_recovered_verified: false,
        };
    };
    if !matches!(k, 3 | 4 | 6) {
        return MovDetection {
            detected: false,
            embedding_k: Some(k),
            bilinear_verified: false,
            ecdlp_recovered_verified: false,
        };
    }
    let ctx = FpkCtx::construct(curve.p, k as usize);
    let a_fpk = Fpk::from_fp(curve.a);
    let b_fpk = Fpk::from_fp(curve.b);
    // Sample R in E(F_{p^k}) \ E(F_p) giving non-degenerate g = e_N(P, R) != 1
    for _ in 0..64 {
        let mut rx = Fpk::zero();
        for i in 0..ctx.k {
            rx.c[i] = rng.gen_range(curve.p);
        }
        if rx.is_in_fp(ctx.k) {
            continue;
        }
        let rx2 = ctx.mul(rx, rx);
        let rx3 = ctx.mul(rx2, rx);
        let rhs = ctx.add(ctx.add(rx3, ctx.mul(a_fpk, rx)), b_fpk);
        let Some(ry) = ctx.sqrt(rhs, rng) else {
            continue;
        };
        let Some(g) = reduced_tate_pairing(curve, &ctx, curve.gen, rx, ry) else {
            continue;
        };
        if g == Fpk::one() {
            continue;
        }
        let g_pow_n = ctx.pow_u128(g, curve.n as u128);
        if g_pow_n != Fpk::one() {
            continue;
        }
        let Some(h) = reduced_tate_pairing(curve, &ctx, q_pt, rx, ry) else {
            continue;
        };
        let bilinear_ok = h == ctx.pow_u128(g, secret_k as u128);
        let rec = bsgs_fpk(&ctx, g, h, curve.n);
        let rec_ok = rec == Some(secret_k) && curve.mul(curve.gen, secret_k) == q_pt;
        return MovDetection {
            detected: true,
            embedding_k: Some(k),
            bilinear_verified: bilinear_ok,
            ecdlp_recovered_verified: rec_ok,
        };
    }
    MovDetection {
        detected: true,
        embedding_k: Some(k),
        bilinear_verified: false,
        ecdlp_recovered_verified: false,
    }
}
