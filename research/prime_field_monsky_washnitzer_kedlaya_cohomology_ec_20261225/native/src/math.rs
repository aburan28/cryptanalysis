//! Exact modular arithmetic, Deuring Hasse invariant, Kedlaya Z/p^2 Z Monsky-Washnitzer
//! 2x2 Frobenius matrix, Renes-Costello-Batina Z/p^2 Z complete projective EC arithmetic,
//! Smart anomalous p-adic Coleman log, Teichmuller lift, W=16 negation Pollard rho, and stats.

use std::collections::HashMap;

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

    pub fn gen_range_u64(&mut self, upper: u64) -> u64 {
        assert!(upper > 0);
        let zone = u64::MAX - (u64::MAX % upper);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % upper;
            }
        }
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

#[inline]
pub fn mod_add_u128(a: u128, b: u128, m: u128) -> u128 {
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

#[inline]
pub fn mod_sub_u128(a: u128, b: u128, m: u128) -> u128 {
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}

#[inline]
pub fn mod_mul_u128(a: u128, b: u128, m: u128) -> u128 {
    (a * b) % m
}

pub fn mod_pow_u128(mut base: u128, mut exp: u128, m: u128) -> u128 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u128;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = (res * base) % m;
        }
        base = (base * base) % m;
        exp >>= 1;
    }
    res
}

pub fn mod_inv_u128(a: u128, m: u128) -> Option<u128> {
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
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u128)
}

#[inline]
pub fn mod_inv_u64(a: u64, m: u64) -> Option<u64> {
    mod_inv_u128(a as u128, m as u128).map(|v| v as u64)
}

pub fn legendre_u64(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow_u128(a as u128, ((p - 1) / 2) as u128, p as u128) as u64;
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Exact affine elliptic curve point over F_p.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum AffPt {
    Inf,
    Pt(u64, u64),
}

pub fn ec_add_fp(p1: AffPt, p2: AffPt, a: u64, p: u64) -> AffPt {
    let pm = p as u128;
    match (p1, p2) {
        (AffPt::Inf, q) => q,
        (q, AffPt::Inf) => q,
        (AffPt::Pt(x1, y1), AffPt::Pt(x2, y2)) => {
            if x1 == x2 {
                if (y1 + y2) % p == 0 {
                    return AffPt::Inf;
                }
                let num = (3u128 * (x1 as u128) * (x1 as u128) + (a as u128)) % pm;
                let den = (2u128 * (y1 as u128)) % pm;
                let inv = mod_inv_u128(den, pm).expect("invertible 2y");
                let lam = (num * inv) % pm;
                let x3 = (lam * lam + 2 * pm - (x1 as u128) - (x2 as u128)) % pm;
                let y3 = (lam * ((x1 as u128) + pm - x3) + pm - (y1 as u128)) % pm;
                AffPt::Pt(x3 as u64, y3 as u64)
            } else {
                let num = ((y2 as u128) + pm - (y1 as u128)) % pm;
                let den = ((x2 as u128) + pm - (x1 as u128)) % pm;
                let inv = mod_inv_u128(den, pm).expect("invertible dx");
                let lam = (num * inv) % pm;
                let x3 = (lam * lam + 2 * pm - (x1 as u128) - (x2 as u128)) % pm;
                let y3 = (lam * ((x1 as u128) + pm - x3) + pm - (y1 as u128)) % pm;
                AffPt::Pt(x3 as u64, y3 as u64)
            }
        }
    }
}

pub fn ec_mul_fp(mut k: u64, mut base: AffPt, a: u64, p: u64) -> AffPt {
    let mut acc = AffPt::Inf;
    while k > 0 {
        if k & 1 == 1 {
            acc = ec_add_fp(acc, base, a, p);
        }
        base = ec_add_fp(base, base, a, p);
        k >>= 1;
    }
    acc
}

pub fn ec_point_count_exact(p: u64, a: u64, b: u64) -> u64 {
    let pm = p as u128;
    let mut pts = 1u64;
    for x in 0..p {
        let xu = x as u128;
        let rhs = ((xu * xu % pm) * xu + (a as u128) * xu + (b as u128)) % pm;
        if rhs == 0 {
            pts += 1;
        } else if legendre_u64(rhs as u64, p) == 1 {
            pts += 2;
        }
    }
    pts
}

/// Panel 1A: Exact Deuring Hasse invariant A_p = [x^{p-1}] (x^3 + a*x + b)^{(p-1)/2} mod p
/// in O(p) modular arithmetic using exact multinomial coefficients.
pub fn deuring_hasse_invariant(p: u64, a: u64, b: u64) -> u64 {
    assert!(p >= 5 && p % 2 == 1);
    let m = ((p - 1) / 2) as usize;
    let pm = p as u128;

    let mut fact = vec![1u64; m + 1];
    for i in 1..=m {
        fact[i] = ((fact[i - 1] as u128 * i as u128) % pm) as u64;
    }
    let mut inv_fact = vec![1u64; m + 1];
    inv_fact[m] = mod_inv_u64(fact[m], p).expect("m! invertible mod p");
    for i in (1..=m).rev() {
        inv_fact[i - 1] = ((inv_fact[i] as u128 * i as u128) % pm) as u64;
    }

    let j_lo = m.div_ceil(2);
    let j_hi = (2 * m) / 3;
    let mut sum = 0u128;
    for j in j_lo..=j_hi {
        let k = 2 * m - 3 * j;
        let l = 2 * j - m;
        // multinomial m! / (j! k! l!) mod p
        let mut term = fact[m] as u128;
        term = (term * inv_fact[j] as u128) % pm;
        term = (term * inv_fact[k] as u128) % pm;
        term = (term * inv_fact[l] as u128) % pm;
        if k > 0 {
            if a.is_multiple_of(p) {
                continue;
            }
            term = (term * mod_pow_u128((a % p) as u128, k as u128, pm)) % pm;
        }
        if l > 0 {
            if b.is_multiple_of(p) {
                continue;
            }
            term = (term * mod_pow_u128((b % p) as u128, l as u128, pm)) % pm;
        }
        sum += term;
        if sum >= pm {
            sum -= pm;
        }
    }
    (sum % pm) as u64
}

// ============================================================================
// Panel 1B: Exact Z/p^2 Z Kedlaya Monsky-Washnitzer 2x2 Frobenius Matrix M_F
// ============================================================================

fn poly_trim(v: &mut Vec<u128>) {
    while v.len() > 1 && *v.last().unwrap() == 0 {
        v.pop();
    }
    if v.is_empty() {
        v.push(0);
    }
}

fn poly_add(a: &[u128], b: &[u128], m: u128) -> Vec<u128> {
    let n = a.len().max(b.len());
    let mut out = vec![0u128; n];
    for i in 0..n {
        let av = if i < a.len() { a[i] % m } else { 0 };
        let bv = if i < b.len() { b[i] % m } else { 0 };
        out[i] = mod_add_u128(av, bv, m);
    }
    poly_trim(&mut out);
    out
}

fn poly_sub(a: &[u128], b: &[u128], m: u128) -> Vec<u128> {
    let n = a.len().max(b.len());
    let mut out = vec![0u128; n];
    for i in 0..n {
        let av = if i < a.len() { a[i] % m } else { 0 };
        let bv = if i < b.len() { b[i] % m } else { 0 };
        out[i] = mod_sub_u128(av, bv, m);
    }
    poly_trim(&mut out);
    out
}

fn poly_mul(a: &[u128], b: &[u128], m: u128) -> Vec<u128> {
    let mut out = vec![0u128; a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        let av = av % m;
        if av == 0 {
            continue;
        }
        for (j, &bv) in b.iter().enumerate() {
            let bv = bv % m;
            if bv != 0 {
                out[i + j] = mod_add_u128(out[i + j], mod_mul_u128(av, bv, m), m);
            }
        }
    }
    poly_trim(&mut out);
    out
}

fn poly_divmod(a: &[u128], b: &[u128], m: u128) -> (Vec<u128>, Vec<u128>) {
    let mut rem: Vec<u128> = a.iter().map(|&c| c % m).collect();
    poly_trim(&mut rem);
    let mut div: Vec<u128> = b.iter().map(|&c| c % m).collect();
    poly_trim(&mut div);
    let db = div.len() - 1;
    let inv_lb = mod_inv_u128(div[db], m).expect("leading coeff unit");
    if rem.len() - 1 < db {
        return (vec![0], rem);
    }
    let mut q = vec![0u128; rem.len() - db];
    for i in (db..rem.len()).rev() {
        let c = mod_mul_u128(rem[i], inv_lb, m);
        q[i - db] = c;
        if c != 0 {
            for j in 0..=db {
                let prod = mod_mul_u128(c, div[j], m);
                rem[i - db + j] = mod_sub_u128(rem[i - db + j], prod, m);
            }
        }
    }
    poly_trim(&mut q);
    poly_trim(&mut rem);
    (q, rem)
}

fn poly_deriv(a: &[u128], m: u128) -> Vec<u128> {
    if a.len() <= 1 {
        return vec![0];
    }
    let mut out = Vec::with_capacity(a.len() - 1);
    for (i, &c) in a.iter().enumerate().skip(1) {
        out.push(mod_mul_u128(i as u128, c % m, m));
    }
    poly_trim(&mut out);
    out
}

fn poly_xgcd(a: &[u128], b: &[u128], m: u128) -> (Vec<u128>, Vec<u128>) {
    let mut r0 = a.to_vec();
    let mut r1 = b.to_vec();
    let mut s0 = vec![1u128];
    let mut s1 = vec![0u128];
    let mut t0 = vec![0u128];
    let mut t1 = vec![1u128];
    while !(r1.len() == 1 && r1[0] == 0) {
        let (q, r2) = poly_divmod(&r0, &r1, m);
        let s2 = poly_sub(&s0, &poly_mul(&q, &s1, m), m);
        let t2 = poly_sub(&t0, &poly_mul(&q, &t1, m), m);
        r0 = r1;
        r1 = r2;
        s0 = s1;
        s1 = s2;
        t0 = t1;
        t1 = t2;
    }
    let inv = mod_inv_u128(r0[0], m).expect("resultant unit mod p^M");
    let r = s0.into_iter().map(|c| mod_mul_u128(c, inv, m)).collect();
    let s = t0.into_iter().map(|c| mod_mul_u128(c, inv, m)).collect();
    (r, s)
}

fn binom_neg_half_mod(k: usize, m: u128) -> u128 {
    let mut num = 1u128;
    let mut den = 1u128;
    for i in 0..k {
        let factor = (2 * i + 1) as u128;
        let neg_factor = m - (factor % m);
        num = mod_mul_u128(num, neg_factor, m);
        den = mod_mul_u128(den, (2 * (i + 1)) as u128, m);
    }
    mod_mul_u128(num, mod_inv_u128(den, m).expect("2k! unit mod p^M"), m)
}

#[derive(Clone, Copy, Debug)]
pub struct MwMatrix2x2 {
    pub m00: u64,
    pub m01: u64,
    pub m10: u64,
    pub m11: u64,
    pub trace_mod_p2: u64,
    pub det_mod_p2: u64,
}

/// Computes the exact 2x2 Monsky-Washnitzer Frobenius matrix M_F mod p^2 on
/// H^1_MW(E) = span{dx/(2y), x*dx/(2y)} for y^2 = x^3 + a*x + b via Griffiths-Dwork reduction.
pub fn kedlaya_mw_frobenius_matrix(p: u64, a: u64, b: u64) -> MwMatrix2x2 {
    assert!((5..=59).contains(&p));
    let pu = p as u128;
    let p2 = pu * pu;
    let m_work = pu.pow(6);
    let k_max: usize = 3;

    let f = vec![(b as u128) % m_work, (a as u128) % m_work, 0, 1];
    let fp = poly_deriv(&f, m_work);
    let (bez_r, bez_s) = poly_xgcd(&f, &fp, m_work);

    // D(x) = f(x^p) - f(x)^p (divisible by p)
    let mut fxp = vec![0u128; (3 * p as usize) + 1];
    fxp[0] = (b as u128) % m_work;
    fxp[p as usize] = (a as u128) % m_work;
    fxp[3 * p as usize] = 1;

    let mut f_pow_p = vec![1u128];
    let mut base = f.clone();
    let mut e = p;
    while e > 0 {
        if e & 1 == 1 {
            f_pow_p = poly_mul(&f_pow_p, &base, m_work);
        }
        base = poly_mul(&base, &base, m_work);
        e >>= 1;
    }
    let d_poly = poly_sub(&fxp, &f_pow_p, m_work);
    assert!(d_poly.iter().all(|&c| c % pu == 0));

    let s_max = ((p as usize) * (2 * k_max + 1) - 1) / 2;
    let mut cols = [(0u64, 0u64); 2];

    for (basis_i, col_out) in cols.iter_mut().enumerate() {
        let mut levels: Vec<Vec<u128>> = vec![vec![0u128]; s_max + 1];
        let mut d_pow = vec![1u128];
        for k in 0..=k_max {
            let coeff = mod_mul_u128(pu, binom_neg_half_mod(k, m_work), m_work);
            let shift = basis_i * (p as usize) + (p as usize) - 1;
            let mut term = vec![0u128; shift + d_pow.len()];
            for (idx, &c) in d_pow.iter().enumerate() {
                term[shift + idx] = mod_mul_u128(c, coeff, m_work);
            }
            poly_trim(&mut term);
            let s_k = ((p as usize) * (2 * k + 1) - 1) / 2;
            levels[s_k] = poly_add(&levels[s_k], &term, m_work);
            if k < k_max {
                d_pow = poly_mul(&d_pow, &d_poly, m_work);
            }
        }

        let mut cur_mod = m_work;
        for r in (1..=s_max).rev() {
            let a_poly = std::mem::replace(&mut levels[r], vec![0u128]);
            if a_poly.len() == 1 && a_poly[0] == 0 {
                continue;
            }
            let (q_poly, c_poly) = poly_divmod(&a_poly, &f, cur_mod);
            levels[r - 1] = poly_add(&levels[r - 1], &q_poly, cur_mod);
            if !(c_poly.len() == 1 && c_poly[0] == 0) {
                let mut u_poly = poly_mul(&c_poly, &bez_r, cur_mod);
                let v_raw = poly_mul(&c_poly, &bez_s, cur_mod);
                let (qv, rv) = poly_divmod(&v_raw, &f, cur_mod);
                u_poly = poly_add(&u_poly, &poly_mul(&qv, &fp, cur_mod), cur_mod);
                let vp = poly_deriv(&rv, cur_mod);

                let denom = (2 * r - 1) as u128;
                let mut d_rem = denom;
                let mut div_p = 1u128;
                while d_rem.is_multiple_of(pu) {
                    d_rem /= pu;
                    div_p *= pu;
                }
                let mut two_vp: Vec<u128> =
                    vp.iter().map(|&c| mod_mul_u128(2, c, cur_mod)).collect();
                if div_p > 1 {
                    for &c in &two_vp {
                        assert_eq!(c % div_p, 0, "p-divisibility in vertical GD step");
                    }
                    cur_mod /= div_p;
                    let inv_d = mod_inv_u128(d_rem, cur_mod).expect("unit denom");
                    for c in &mut two_vp {
                        *c = mod_mul_u128(*c / div_p, inv_d, cur_mod);
                    }
                    for c in &mut u_poly {
                        *c %= cur_mod;
                    }
                    for c in &mut levels[r - 1] {
                        *c %= cur_mod;
                    }
                } else {
                    let inv_d = mod_inv_u128(d_rem, cur_mod).expect("unit denom");
                    for c in &mut two_vp {
                        *c = mod_mul_u128(*c, inv_d, cur_mod);
                    }
                }
                let combined = poly_add(&u_poly, &two_vp, cur_mod);
                levels[r - 1] = poly_add(&levels[r - 1], &combined, cur_mod);
            }
        }

        // Horizontal reduction at r = 0
        let mut a0: Vec<u128> = levels[0].iter().map(|&c| c % cur_mod).collect();
        for d in (2..a0.len()).rev() {
            let mut c = a0[d] % cur_mod;
            if c == 0 {
                continue;
            }
            let denom = (2 * d - 1) as u128;
            let mut d_rem = denom;
            let mut div_p = 1u128;
            while d_rem.is_multiple_of(pu) {
                d_rem /= pu;
                div_p *= pu;
            }
            if div_p > 1 {
                assert_eq!(c % div_p, 0, "p-divisibility in horizontal GD step");
                cur_mod /= div_p;
                c /= div_p;
                for v in &mut a0 {
                    *v %= cur_mod;
                }
            }
            let inv_d = mod_inv_u128(d_rem, cur_mod).expect("unit horiz denom");
            let neg_c = if c == 0 { 0 } else { cur_mod - c };
            let c2 = mod_mul_u128(
                mod_mul_u128(neg_c, (2 * d - 3) as u128, cur_mod),
                mod_mul_u128((a as u128) % cur_mod, inv_d, cur_mod),
                cur_mod,
            );
            a0[d - 2] = mod_add_u128(a0[d - 2], c2, cur_mod);
            if d >= 3 {
                let c3 = mod_mul_u128(
                    mod_mul_u128(neg_c, (2 * (d - 2)) as u128, cur_mod),
                    mod_mul_u128((b as u128) % cur_mod, inv_d, cur_mod),
                    cur_mod,
                );
                a0[d - 3] = mod_add_u128(a0[d - 3], c3, cur_mod);
            }
            a0[d] = 0;
        }
        assert_eq!(cur_mod % p2, 0, "sufficient p^2 precision retained");
        let c0 = (a0.first().copied().unwrap_or(0) % p2) as u64;
        let c1 = (a0.get(1).copied().unwrap_or(0) % p2) as u64;
        *col_out = (c0, c1);
    }

    let m00 = cols[0].0;
    let m10 = cols[0].1;
    let m01 = cols[1].0;
    let m11 = cols[1].1;
    let trace_mod_p2 = ((m00 as u128 + m11 as u128) % p2) as u64;
    let det_pos = ((m00 as u128) * (m11 as u128)) % p2;
    let det_neg = ((m01 as u128) * (m10 as u128)) % p2;
    let det_mod_p2 = mod_sub_u128(det_pos, det_neg, p2) as u64;
    MwMatrix2x2 {
        m00,
        m01,
        m10,
        m11,
        trace_mod_p2,
        det_mod_p2,
    }
}

// ============================================================================
// Complete Projective Renes-Costello-Batina (2016) Group Law over Z/p^2 Z
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ProjPt {
    pub x: u128,
    pub y: u128,
    pub z: u128,
}

impl ProjPt {
    pub const INF: Self = Self { x: 0, y: 1, z: 0 };
}

pub fn rcb_add(p1: ProjPt, p2: ProjPt, a: u128, b3: u128, m: u128) -> ProjPt {
    let t0 = mod_mul_u128(p1.x, p2.x, m);
    let t1 = mod_mul_u128(p1.y, p2.y, m);
    let t2 = mod_mul_u128(p1.z, p2.z, m);

    let mut t3 = mod_mul_u128(mod_add_u128(p1.x, p1.y, m), mod_add_u128(p2.x, p2.y, m), m);
    let mut t4 = mod_add_u128(t0, t1, m);
    t3 = mod_sub_u128(t3, t4, m);

    t4 = mod_mul_u128(mod_add_u128(p1.x, p1.z, m), mod_add_u128(p2.x, p2.z, m), m);
    let mut t5 = mod_add_u128(t0, t2, m);
    t4 = mod_sub_u128(t4, t5, m);

    t5 = mod_mul_u128(mod_add_u128(p1.y, p1.z, m), mod_add_u128(p2.y, p2.z, m), m);
    let mut x3 = mod_add_u128(t1, t2, m);
    t5 = mod_sub_u128(t5, x3, m);

    let mut z3 = mod_mul_u128(a, t4, m);
    x3 = mod_mul_u128(b3, t2, m);
    z3 = mod_add_u128(x3, z3, m);
    x3 = mod_sub_u128(t1, z3, m);
    z3 = mod_add_u128(t1, z3, m);

    let mut y3 = mod_mul_u128(x3, z3, m);
    let mut t1n = mod_add_u128(t0, t0, m);
    t1n = mod_add_u128(t1n, t0, m);
    let mut t2n = mod_mul_u128(a, t2, m);
    let mut t4n = mod_mul_u128(b3, t4, m);
    t1n = mod_add_u128(t1n, t2n, m);
    t2n = mod_sub_u128(t0, t2n, m);
    t2n = mod_mul_u128(a, t2n, m);
    t4n = mod_add_u128(t4n, t2n, m);

    let t0a = mod_mul_u128(t1n, t4n, m);
    y3 = mod_add_u128(y3, t0a, m);

    let t0b = mod_mul_u128(t5, t4n, m);
    x3 = mod_mul_u128(t3, x3, m);
    x3 = mod_sub_u128(x3, t0b, m);

    let t0c = mod_mul_u128(t3, t1n, m);
    z3 = mod_mul_u128(t5, z3, m);
    z3 = mod_add_u128(z3, t0c, m);

    ProjPt {
        x: x3,
        y: y3,
        z: z3,
    }
}

pub fn rcb_mul(mut k: u64, mut base: ProjPt, a: u128, b: u128, m: u128) -> (ProjPt, u64) {
    let b3 = (3 * b) % m;
    let mut acc = ProjPt::INF;
    let mut ops = 0u64;
    while k > 0 {
        if k & 1 == 1 {
            acc = rcb_add(acc, base, a, b3, m);
            ops += 1;
        }
        k >>= 1;
        if k > 0 {
            base = rcb_add(base, base, a, b3, m);
            ops += 1;
        }
    }
    (acc, ops)
}

pub fn lift_point_zp2(x0: u64, y0: u64, a_lift: u128, b_lift: u128, p: u64, shift_u: u64) -> ProjPt {
    let pu = p as u128;
    let p2 = pu * pu;
    let x = ((x0 as u128) + (shift_u as u128) * pu) % p2;
    let x2 = mod_mul_u128(x, x, p2);
    let rhs = mod_add_u128(
        mod_add_u128(mod_mul_u128(x2, x, p2), mod_mul_u128(a_lift, x, p2), p2),
        b_lift % p2,
        p2,
    );
    let y0u = y0 as u128;
    let y0_sq = mod_mul_u128(y0u, y0u, p2);
    let diff = mod_sub_u128(rhs, y0_sq, p2);
    assert_eq!(diff % pu, 0, "valid mod-p point lift");
    let k = diff / pu;
    let inv2y = mod_inv_u128((2 * y0u) % pu, pu).expect("y0 != 0 mod p");
    let delta = (k * inv2y) % pu;
    let y = (y0u + delta * pu) % p2;
    debug_assert_eq!(mod_mul_u128(y, y, p2), rhs);
    ProjPt { x, y, z: 1 }
}

/// Extracts psi(P) = (-X/Y mod p^2) / p in F_p for P in E_1(Z/p^2 Z).
pub fn formal_log_mod_p(pt: ProjPt, p: u64) -> u64 {
    let pu = p as u128;
    let p2 = pu * pu;
    assert_eq!(pt.x % pu, 0, "point must lie in E_1(Z/p^2 Z) (X == 0 mod p)");
    assert_eq!(pt.z % pu, 0, "point must lie in E_1(Z/p^2 Z) (Z == 0 mod p)");
    assert_ne!(pt.y % pu, 0, "Y must be a unit mod p");
    let inv_y = mod_inv_u128(pt.y, p2).expect("Y unit mod p^2");
    let neg_x = if pt.x == 0 { 0 } else { p2 - pt.x };
    let t = mod_mul_u128(neg_x, inv_y, p2);
    assert_eq!(t % pu, 0);
    (t / pu) as u64
}

/// Smart's O(log p) p-adic Coleman / formal-log ECDLP solver for anomalous curves (#E(F_p) = p).
pub fn smart_anomalous_solve(
    p: u64,
    a: u64,
    b: u64,
    g: (u64, u64),
    q: (u64, u64),
    q_shift_u: u64,
) -> (u64, u64) {
    let pu = p as u128;
    let p2 = pu * pu;
    let a_lift = a as u128;
    let mut b_lift = b as u128;
    // Choose a non-canonical lift where psi([p]G_lift) != 0 mod p
    let (psi_g, ops_g) = loop {
        let g_lift = lift_point_zp2(g.0, g.1, a_lift, b_lift, p, 0);
        let (pg, ops) = rcb_mul(p, g_lift, a_lift, b_lift, p2);
        let psi = formal_log_mod_p(pg, p);
        if psi != 0 {
            break (psi, ops);
        }
        b_lift = (b_lift + pu) % p2;
    };
    let q_lift = lift_point_zp2(q.0, q.1, a_lift, b_lift, p, q_shift_u);
    let (pq, ops_q) = rcb_mul(p, q_lift, a_lift, b_lift, p2);
    let psi_q = formal_log_mod_p(pq, p);
    let inv_g = mod_inv_u64(psi_g, p).expect("psi_g nonzero");
    let k_rec = ((psi_q as u128 * inv_g as u128) % pu) as u64;
    (k_rec, ops_g + ops_q)
}

// ============================================================================
// W = 16 Negation Equivalence-Class Pollard Rho (O(1) Walk State)
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub group_ops: u64,
    pub dp_stored: usize,
    pub walk_state_bytes: usize,
    pub verified: bool,
}

#[inline]
fn canonicalize_neg(pt: AffPt, a: u64, b: u64, p: u64, n: u64) -> (AffPt, u64, u64) {
    match pt {
        AffPt::Inf => (AffPt::Inf, a, b),
        AffPt::Pt(x, y) => {
            if y > p / 2 {
                let neg_a = if a == 0 { 0 } else { n - a };
                let neg_b = if b == 0 { 0 } else { n - b };
                (AffPt::Pt(x, p - y), neg_a, neg_b)
            } else {
                (AffPt::Pt(x, y), a, b)
            }
        }
    }
}

pub fn pollard_rho_neg_w16(
    p: u64,
    a: u64,
    n: u64,
    g: AffPt,
    q: AffPt,
    seed: u64,
) -> RhoResult {
    const W: usize = 16;
    const R: usize = 32;
    let mut rng = SplitMix64::new(seed);

    let mut step_pts = [AffPt::Inf; R];
    let mut step_a = [0u64; R];
    let mut step_b = [0u64; R];
    for j in 0..R {
        let aj = rng.gen_range_u64(n - 1) + 1;
        let bj = rng.gen_range_u64(n - 1) + 1;
        step_a[j] = aj;
        step_b[j] = bj;
        step_pts[j] = ec_add_fp(ec_mul_fp(aj, g, a, p), ec_mul_fp(bj, q, a, p), a, p);
    }

    // DP mask: theta = 1/8 for <= 16b, 1/16 for >= 18b
    let dp_mask: u64 = if n < (1 << 17) { 7 } else { 15 };
    let max_trail: u64 = (dp_mask + 1) * 48;

    #[derive(Clone, Copy)]
    struct Walk {
        pt: AffPt,
        ca: u64,
        cb: u64,
        prev_x: u64,
        trail: u64,
    }

    let make_walk = |rng: &mut SplitMix64| -> Walk {
        let ca = rng.gen_range_u64(n - 1) + 1;
        let cb = rng.gen_range_u64(n - 1) + 1;
        let raw = ec_add_fp(ec_mul_fp(ca, g, a, p), ec_mul_fp(cb, q, a, p), a, p);
        let (pt, ca, cb) = canonicalize_neg(raw, ca, cb, p, n);
        Walk {
            pt,
            ca,
            cb,
            prev_x: u64::MAX,
            trail: 0,
        }
    };

    let mut walks = [Walk {
        pt: AffPt::Inf,
        ca: 0,
        cb: 0,
        prev_x: u64::MAX,
        trail: 0,
    }; W];
    for w in &mut walks {
        *w = make_walk(&mut rng);
    }

    // Map x -> (ca, cb) for canonical y <= p/2
    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut group_ops = 0u64;

    loop {
        for w in &mut walks {
            let x_cur = match w.pt {
                AffPt::Inf => {
                    *w = make_walk(&mut rng);
                    continue;
                }
                AffPt::Pt(x, _) => x,
            };
            let mut j = (x_cur as usize) & (R - 1);
            let next_raw = ec_add_fp(w.pt, step_pts[j], a, p);
            group_ops += 1;
            let mut na = (w.ca + step_a[j]) % n;
            let mut nb = (w.cb + step_b[j]) % n;
            let (mut npt, mut nca, mut ncb) = canonicalize_neg(next_raw, na, nb, p, n);

            // Fruitless 2-cycle escape
            if let AffPt::Pt(nx, _) = npt {
                if nx == w.prev_x {
                    j = (j + 1) & (R - 1);
                    let esc_raw = ec_add_fp(w.pt, step_pts[j], a, p);
                    group_ops += 1;
                    na = (w.ca + step_a[j]) % n;
                    nb = (w.cb + step_b[j]) % n;
                    let esc = canonicalize_neg(esc_raw, na, nb, p, n);
                    npt = esc.0;
                    nca = esc.1;
                    ncb = esc.2;
                }
            }

            w.prev_x = x_cur;
            w.pt = npt;
            w.ca = nca;
            w.cb = ncb;
            w.trail += 1;

            if let AffPt::Pt(nx, _) = w.pt {
                if (nx & dp_mask) == 0 {
                    if let Some(&(oa, ob)) = dp_table.get(&nx) {
                        // Canonical y <= p/2 guarantees identical point (same sign)
                        let db = if w.cb >= ob {
                            w.cb - ob
                        } else {
                            n + w.cb - ob
                        };
                        if db != 0 {
                            let da = if oa >= w.ca {
                                oa - w.ca
                            } else {
                                n + oa - w.ca
                            };
                            if let Some(inv_db) = mod_inv_u64(db, n) {
                                let k_rec = ((da as u128 * inv_db as u128) % (n as u128)) as u64;
                                if ec_mul_fp(k_rec, g, a, p) == q {
                                    return RhoResult {
                                        k_rec,
                                        group_ops,
                                        dp_stored: dp_table.len(),
                                        walk_state_bytes: W * std::mem::size_of::<Walk>(),
                                        verified: true,
                                    };
                                }
                            }
                        }
                        // Trivial collision -> re-seed walk
                        *w = make_walk(&mut rng);
                    } else {
                        dp_table.insert(nx, (w.ca, w.cb));
                        w.trail = 0;
                    }
                } else if w.trail > max_trail {
                    *w = make_walk(&mut rng);
                }
            } else {
                *w = make_walk(&mut rng);
            }
        }
    }
}

// ============================================================================
// Statistical Audit Helpers (AUC, Bias-Corrected MI, Pearson r, OLS)
// ============================================================================

/// ROC AUC for predicting `label == true` using `score` (ties split 0.5).
pub fn roc_auc(scores: &[u64], labels: &[bool]) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let mut pairs: Vec<(u64, bool)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_unstable_by_key(|&(s, _)| s);
    let n_pos = labels.iter().filter(|&&b| b).count() as f64;
    let n_neg = (labels.len() as f64) - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        let pos_in_tie = pairs[i..j].iter().filter(|&&(_, b)| b).count() as f64;
        rank_sum_pos += pos_in_tie * avg_rank;
        i = j;
    }
    let u = rank_sum_pos - n_pos * (n_pos + 1.0) * 0.5;
    u / (n_pos * n_neg)
}

/// Hanley-McNeil / Mann-Whitney null standard error for AUC = 0.5.
pub fn auc_z_score(auc: f64, n_pos: usize, n_neg: usize) -> f64 {
    if n_pos == 0 || n_neg == 0 {
        return 0.0;
    }
    let np = n_pos as f64;
    let nn = n_neg as f64;
    let var = (np + nn + 1.0) / (12.0 * np * nn);
    (auc - 0.5) / var.sqrt()
}

/// Miller-Madow bias-corrected mutual information in bits across `bins x bins` histogram.
pub fn miller_madow_mi_bits(xs: &[u64], x_max: u64, ys: &[u64], y_max: u64, bins: usize) -> f64 {
    let n = xs.len();
    assert_eq!(n, ys.len());
    if n == 0 || bins < 2 {
        return 0.0;
    }
    let mut joint = vec![0usize; bins * bins];
    let mut mx = vec![0usize; bins];
    let mut my = vec![0usize; bins];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let bx = (((x as u128) * (bins as u128)) / (x_max.max(1) as u128)).min((bins - 1) as u128)
            as usize;
        let by = (((y as u128) * (bins as u128)) / (y_max.max(1) as u128)).min((bins - 1) as u128)
            as usize;
        joint[bx * bins + by] += 1;
        mx[bx] += 1;
        my[by] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0f64;
    let mut k_xy = 0usize;
    let mut k_x = 0usize;
    let mut k_y = 0usize;
    for &c in &mx {
        if c > 0 {
            k_x += 1;
        }
    }
    for &c in &my {
        if c > 0 {
            k_y += 1;
        }
    }
    for bx in 0..bins {
        for by in 0..bins {
            let c = joint[bx * bins + by];
            if c > 0 {
                k_xy += 1;
                let pxy = (c as f64) / nf;
                let px = (mx[bx] as f64) / nf;
                let py = (my[by] as f64) / nf;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let df = (k_xy as isize) - (k_x as isize) - (k_y as isize) + 1;
    let bias = if df > 0 {
        (df as f64) / (2.0 * nf * std::f64::consts::LN_2)
    } else {
        0.0
    };
    (mi - bias).max(0.0)
}

/// Ordinary least squares slope on `(x_i, y_i)` with 95% confidence interval half-width.
pub fn ols_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let xm = xs.iter().sum::<f64>() / n;
    let ym = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        sxx += (x - xm) * (x - xm);
        sxy += (x - xm) * (y - ym);
    }
    let slope = sxy / sxx;
    let intercept = ym - slope * xm;
    let mut rss = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (intercept + slope * x);
        rss += r * r;
    }
    let se = if xs.len() > 2 {
        ((rss / (n - 2.0)) / sxx).sqrt()
    } else {
        0.0
    };
    (slope, 1.96 * se)
}
