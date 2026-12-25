#![forbid(unsafe_code)]

use std::collections::HashMap;

use crate::field_ec::{fp_add, fp_inv, fp_mul, fp_neg, fp_sub, Curve, Pt, Rng};

/// Sparse multivariate polynomial over `F_p` in `nvars <= 5` variables.
/// Monomial key packs `(tot_deg, e_0, e_1, e_2, e_3, e_4)` into `u64`:
/// `(tot_deg << 40) | (e0 << 32) | (e1 << 24) | (e2 << 16) | (e3 << 8) | e4`.
#[derive(Clone, Debug)]
pub struct MPoly {
    pub nvars: usize,
    pub terms: Vec<(u64, u64)>, // sorted strictly descending by key
}

#[inline]
pub fn pack_exps(exps: &[u8; 5]) -> u64 {
    let tot = (exps[0] as u64)
        + (exps[1] as u64)
        + (exps[2] as u64)
        + (exps[3] as u64)
        + (exps[4] as u64);
    (tot << 40)
        | ((exps[0] as u64) << 32)
        | ((exps[1] as u64) << 24)
        | ((exps[2] as u64) << 16)
        | ((exps[3] as u64) << 8)
        | (exps[4] as u64)
}

#[inline]
pub fn unpack_exps(key: u64) -> [u8; 5] {
    [
        ((key >> 32) & 0xFF) as u8,
        ((key >> 24) & 0xFF) as u8,
        ((key >> 16) & 0xFF) as u8,
        ((key >> 8) & 0xFF) as u8,
        (key & 0xFF) as u8,
    ]
}

#[inline]
pub fn key_total_deg(key: u64) -> usize {
    ((key >> 40) & 0xFF) as usize
}

impl MPoly {
    pub fn zero(nvars: usize) -> Self {
        Self {
            nvars,
            terms: Vec::new(),
        }
    }

    pub fn constant(nvars: usize, c: u64, p: u64) -> Self {
        let c = c % p;
        if c == 0 {
            Self::zero(nvars)
        } else {
            Self {
                nvars,
                terms: vec![(0, c)],
            }
        }
    }

    pub fn var(nvars: usize, idx: usize) -> Self {
        assert!(idx < nvars && nvars <= 5);
        let mut e = [0u8; 5];
        e[idx] = 1;
        Self {
            nvars,
            terms: vec![(pack_exps(&e), 1)],
        }
    }

    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    pub fn total_deg(&self) -> usize {
        self.terms
            .first()
            .map(|&(k, _)| key_total_deg(k))
            .unwrap_or(0)
    }

    pub fn max_ind_deg(&self) -> usize {
        let mut mx = 0usize;
        for &(k, _) in &self.terms {
            let e = unpack_exps(k);
            for &ei in &e[..self.nvars] {
                mx = mx.max(ei as usize);
            }
        }
        mx
    }

    pub fn top_homogeneous(&self) -> Self {
        let d = self.total_deg();
        let terms = self
            .terms
            .iter()
            .copied()
            .filter(|&(k, _)| key_total_deg(k) == d)
            .collect();
        Self {
            nvars: self.nvars,
            terms,
        }
    }

    pub fn scale(&self, c: u64, p: u64) -> Self {
        let c = c % p;
        if c == 0 || self.is_zero() {
            return Self::zero(self.nvars);
        }
        if c == 1 {
            return self.clone();
        }
        let mut terms = Vec::with_capacity(self.terms.len());
        for &(k, v) in &self.terms {
            let nv = fp_mul(v, c, p);
            if nv != 0 {
                terms.push((k, nv));
            }
        }
        Self {
            nvars: self.nvars,
            terms,
        }
    }

    pub fn neg(&self, p: u64) -> Self {
        Self {
            nvars: self.nvars,
            terms: self.terms.iter().map(|&(k, v)| (k, fp_neg(v, p))).collect(),
        }
    }

    pub fn add(&self, rhs: &Self, p: u64) -> Self {
        debug_assert_eq!(self.nvars, rhs.nvars);
        let mut out = Vec::with_capacity(self.terms.len() + rhs.terms.len());
        let (mut i, mut j) = (0usize, 0usize);
        while i < self.terms.len() && j < rhs.terms.len() {
            let (ka, va) = self.terms[i];
            let (kb, vb) = rhs.terms[j];
            if ka > kb {
                out.push((ka, va));
                i += 1;
            } else if kb > ka {
                out.push((kb, vb));
                j += 1;
            } else {
                let s = fp_add(va, vb, p);
                if s != 0 {
                    out.push((ka, s));
                }
                i += 1;
                j += 1;
            }
        }
        if i < self.terms.len() {
            out.extend_from_slice(&self.terms[i..]);
        }
        if j < rhs.terms.len() {
            out.extend_from_slice(&rhs.terms[j..]);
        }
        Self {
            nvars: self.nvars,
            terms: out,
        }
    }

    pub fn sub(&self, rhs: &Self, p: u64) -> Self {
        self.add(&rhs.neg(p), p)
    }

    pub fn mul(&self, rhs: &Self, p: u64) -> Self {
        debug_assert_eq!(self.nvars, rhs.nvars);
        if self.is_zero() || rhs.is_zero() {
            return Self::zero(self.nvars);
        }
        let mut acc: HashMap<u64, u64> =
            HashMap::with_capacity((self.terms.len() * rhs.terms.len()).min(8192));
        for &(ka, va) in &self.terms {
            for &(kb, vb) in &rhs.terms {
                // Exponents per variable remain <= 64, so direct u64 key sum preserves tot_deg and all slots!
                let k = ka + kb;
                let prod = fp_mul(va, vb, p);
                let e = acc.entry(k).or_insert(0);
                *e = fp_add(*e, prod, p);
            }
        }
        let mut terms: Vec<(u64, u64)> = acc.into_iter().filter(|&(_, v)| v != 0).collect();
        terms.sort_unstable_by_key(|a| std::cmp::Reverse(a.0));
        Self {
            nvars: self.nvars,
            terms,
        }
    }

    pub fn eval(&self, vals: &[u64], p: u64) -> u64 {
        assert!(vals.len() >= self.nvars);
        let mut sum = 0u64;
        for &(k, coeff) in &self.terms {
            let exps = unpack_exps(k);
            let mut term = coeff;
            for i in 0..self.nvars {
                let mut e = exps[i];
                let mut base = vals[i] % p;
                while e > 0 {
                    if (e & 1) == 1 {
                        term = fp_mul(term, base, p);
                    }
                    base = fp_mul(base, base, p);
                    e >>= 1;
                }
            }
            sum = fp_add(sum, term, p);
        }
        sum
    }

    pub fn to_msolve_string(&self, var_prefix: &str) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let mut s = String::with_capacity(self.terms.len() * 14);
        for (idx, &(k, c)) in self.terms.iter().enumerate() {
            if idx > 0 {
                s.push_str(" + ");
            }
            s.push_str(&c.to_string());
            let exps = unpack_exps(k);
            for (vi, &pw) in exps[..self.nvars].iter().enumerate() {
                if pw == 1 {
                    s.push('*');
                    s.push_str(var_prefix);
                    s.push_str(&(vi + 1).to_string());
                } else if pw > 1 {
                    s.push('*');
                    s.push_str(var_prefix);
                    s.push_str(&(vi + 1).to_string());
                    s.push('^');
                    s.push_str(&pw.to_string());
                }
            }
        }
        s
    }
}

/// Coefficients `(A, B, C)` of `S_3(U, V, W) = A(U,V) W^2 + B(U,V) W + C(U,V)`.
pub fn s3_quad_coeffs(u: &MPoly, v: &MPoly, a: u64, b: u64, p: u64) -> (MPoly, MPoly, MPoly) {
    let n = u.nvars;
    let diff = u.sub(v, p);
    let sum = u.add(v, p);
    let prod = u.mul(v, p);
    let ca = diff.mul(&diff, p);
    let inner = sum
        .mul(&prod.add(&MPoly::constant(n, a, p), p), p)
        .add(&MPoly::constant(n, fp_mul(2 % p, b, p), p), p);
    let cb = inner.scale(fp_neg(2 % p, p), p);
    let p_minus_a = prod.sub(&MPoly::constant(n, a, p), p);
    let cc = p_minus_a
        .mul(&p_minus_a, p)
        .sub(&sum.scale(fp_mul(4 % p, b, p), p), p);
    (ca, cb, cc)
}

/// `4 x 4` Sylvester resultant of two quadratics `A_1 w^2 + B_1 w + C_1` and `A_2 w^2 + B_2 w + C_2`.
pub fn sylvester_res_2_2(
    a1: &MPoly,
    b1: &MPoly,
    c1: &MPoly,
    a2: &MPoly,
    b2: &MPoly,
    c2: &MPoly,
    p: u64,
) -> MPoly {
    let ac = a1.mul(c2, p).sub(&a2.mul(c1, p), p);
    let ab = a1.mul(b2, p).sub(&a2.mul(b1, p), p);
    let bc = b1.mul(c2, p).sub(&b2.mul(c1, p), p);
    ac.mul(&ac, p).sub(&ab.mul(&bc, p), p)
}

/// Build `S_3(x_1, x_2, x_R)` in `m = 2` variables (total degree 4, individual degree 2).
pub fn build_s3_unsym(a: u64, b: u64, x_r: u64, p: u64) -> MPoly {
    let x1 = MPoly::var(2, 0);
    let x2 = MPoly::var(2, 1);
    let xr = MPoly::constant(2, x_r, p);
    let (ca, cb, cc) = s3_quad_coeffs(&x1, &x2, a, b, p);
    let xr2 = xr.mul(&xr, p);
    ca.mul(&xr2, p).add(&cb.mul(&xr, p), p).add(&cc, p)
}

/// Build `S_4(x_1, x_2, x_3, x_R)` in `m = 3` variables (total degree 12, individual degree 4).
pub fn build_s4_unsym(a: u64, b: u64, x_r: u64, p: u64) -> MPoly {
    let x1 = MPoly::var(3, 0);
    let x2 = MPoly::var(3, 1);
    let x3 = MPoly::var(3, 2);
    let xr = MPoly::constant(3, x_r, p);
    let (a1, b1, c1) = s3_quad_coeffs(&x1, &x2, a, b, p);
    let (a2, b2, c2) = s3_quad_coeffs(&x3, &xr, a, b, p);
    sylvester_res_2_2(&a1, &b1, &c1, &a2, &b2, &c2, p)
}

/// Build `S_5(x_1, x_2, x_3, x_4, x_R)` in `m = 4` variables (total degree 32, individual degree 8)
/// via exact `6 x 6` Sylvester resultant `Res_u(S_4(x_1, x_2, x_3, u), S_3(x_4, x_R, u))`.
pub fn build_s5_unsym(a: u64, b: u64, x_r: u64, p: u64) -> MPoly {
    let x1_5 = MPoly::var(5, 0);
    let x2_5 = MPoly::var(5, 1);
    let x3_5 = MPoly::var(5, 2);
    let u_5 = MPoly::var(5, 4);
    let (a12, b12, c12) = s3_quad_coeffs(&x1_5, &x2_5, a, b, p);
    let (a3u, b3u, c3u) = s3_quad_coeffs(&x3_5, &u_5, a, b, p);
    let s4_u = sylvester_res_2_2(&a12, &b12, &c12, &a3u, &b3u, &c3u, p);

    // Bucket coefficients of u^0 .. u^4 into 4-variable polynomials in (x1, x2, x3, x4)
    let mut d_buckets: [Vec<(u64, u64)>; 5] = Default::default();
    for &(k, v) in &s4_u.terms {
        let e = unpack_exps(k);
        let du = e[4] as usize;
        let e4 = [e[0], e[1], e[2], e[3], 0];
        d_buckets[du].push((pack_exps(&e4), v));
    }
    let d_polys: [MPoly; 5] = std::array::from_fn(|idx| {
        let mut t = std::mem::take(&mut d_buckets[idx]);
        t.sort_unstable_by_key(|x| std::cmp::Reverse(x.0));
        MPoly { nvars: 4, terms: t }
    });

    let x4 = MPoly::var(4, 3);
    let xr = MPoly::constant(4, x_r, p);
    let (g2, g1, g0) = s3_quad_coeffs(&x4, &xr, a, b, p);
    let z = MPoly::zero(4);

    let mat: [[&MPoly; 6]; 6] = [
        [&d_polys[4], &d_polys[3], &d_polys[2], &d_polys[1], &d_polys[0], &z],
        [&z, &d_polys[4], &d_polys[3], &d_polys[2], &d_polys[1], &d_polys[0]],
        [&g2, &g1, &g0, &z, &z, &z],
        [&z, &g2, &g1, &g0, &z, &z],
        [&z, &z, &g2, &g1, &g0, &z],
        [&z, &z, &z, &g2, &g1, &g0],
    ];

    // Subset-mask Laplace determinant DP over the 6 rows (at most C(6, 3) = 20 states per step)
    let mut dp: Vec<MPoly> = (0..64).map(|_| MPoly::zero(4)).collect();
    dp[0] = MPoly::constant(4, 1, p);
    for row in &mat {
        let mut ndp: Vec<MPoly> = (0..64).map(|_| MPoly::zero(4)).collect();
        for (mask, cur) in dp.iter().enumerate() {
            if cur.is_zero() {
                continue;
            }
            for (col, entry) in row.iter().enumerate() {
                if (mask & (1 << col)) == 0 && !entry.is_zero() {
                    let inv_cnt = ((mask >> (col + 1)) as u32).count_ones();
                    let prod = cur.mul(entry, p);
                    let nmask = mask | (1 << col);
                    if (inv_cnt & 1) == 1 {
                        ndp[nmask] = ndp[nmask].sub(&prod, p);
                    } else {
                        ndp[nmask] = ndp[nmask].add(&prod, p);
                    }
                }
            }
        }
        dp = ndp;
    }
    dp.pop().unwrap()
}

pub fn build_unsym_semaev_poly(m: usize, a: u64, b: u64, x_r: u64, p: u64) -> MPoly {
    match m {
        2 => build_s3_unsym(a, b, x_r, p),
        3 => build_s4_unsym(a, b, x_r, p),
        4 => build_s5_unsym(a, b, x_r, p),
        _ => panic!("unsupported arity m={m}"),
    }
}

/// Monic factor-base polynomial `M_B(X) = prod_{b in B} (X - b) = sum_{j=0}^d c_j X^j`.
pub fn build_mb_univariate(fb_x: &[u64], p: u64) -> Vec<u64> {
    let mut coeffs = vec![1u64];
    for &root in fb_x {
        let r = root % p;
        let mut nxt = vec![0u64; coeffs.len() + 1];
        for (idx, &c) in coeffs.iter().enumerate() {
            nxt[idx + 1] = fp_add(nxt[idx + 1], c, p);
            nxt[idx] = fp_sub(nxt[idx], fp_mul(c, r, p), p);
        }
        coeffs = nxt;
    }
    coeffs
}

/// Embed univariate `M_B(x_{var_idx})` into `F_p[x_1, ..., x_m]`.
pub fn build_mb_multivariate(mb_coeffs: &[u64], m: usize, var_idx: usize) -> MPoly {
    let mut terms = Vec::with_capacity(mb_coeffs.len());
    for (deg, &c) in mb_coeffs.iter().enumerate() {
        if c != 0 {
            let mut e = [0u8; 5];
            e[var_idx] = deg as u8;
            terms.push((pack_exps(&e), c));
        }
    }
    terms.sort_unstable_by_key(|a| std::cmp::Reverse(a.0));
    MPoly { nvars: m, terms }
}

/// Reduce `poly` modulo `<M_B(x_1), ..., M_B(x_m)>` so every variable has individual degree `< d`.
pub fn reduce_mod_mb_box(poly: &MPoly, m: usize, mb_coeffs: &[u64], p: u64) -> MPoly {
    let d = mb_coeffs.len() - 1;
    let max_ind = poly.max_ind_deg().max(d);
    let mut pows = vec![vec![0u64; d]; max_ind + 1];
    for (k, row) in pows.iter_mut().enumerate().take(d.min(max_ind + 1)) {
        row[k] = 1;
    }
    for k in d..=max_ind {
        let prev = pows[k - 1].clone();
        let top = prev[d - 1];
        let mut nxt = vec![0u64; d];
        nxt[1..d].copy_from_slice(&prev[..(d - 1)]);
        if top != 0 {
            for j in 0..d {
                nxt[j] = fp_sub(nxt[j], fp_mul(top, mb_coeffs[j], p), p);
            }
        }
        pows[k] = nxt;
    }

    let mut cur = poly.terms.clone();
    for var_i in 0..m {
        let mut acc: HashMap<u64, u64> = HashMap::with_capacity(cur.len());
        for &(k, val) in &cur {
            let e = unpack_exps(k);
            let pw = e[var_i] as usize;
            if pw < d {
                let ent = acc.entry(k).or_insert(0);
                *ent = fp_add(*ent, val, p);
            } else {
                for (j, &rc) in pows[pw].iter().enumerate() {
                    if rc != 0 {
                        let mut ne = e;
                        ne[var_i] = j as u8;
                        let nk = pack_exps(&ne);
                        let ent = acc.entry(nk).or_insert(0);
                        *ent = fp_add(*ent, fp_mul(val, rc, p), p);
                    }
                }
            }
        }
        cur = acc.into_iter().filter(|&(_, v)| v != 0).collect();
    }
    cur.sort_unstable_by_key(|a| std::cmp::Reverse(a.0));
    MPoly {
        nvars: m,
        terms: cur,
    }
}

/// Fast Fundamental-Theorem-of-Symmetric-Polynomials decomposer over `F_p` for `m <= 4, max_ind_deg <= 8`.
pub struct SymDecomposer {
    pub m: usize,
    pub p: u64,
    dom_table: HashMap<u64, Vec<(u64, u64)>>, // e_monomial_key -> dominant x-terms (lex_key, coeff)
}

#[inline]
fn is_dominant(exps: &[u8; 5], m: usize) -> bool {
    for i in 0..(m - 1) {
        if exps[i] < exps[i + 1] {
            return false;
        }
    }
    true
}

#[inline]
fn lex_only_key(exps: &[u8; 5]) -> u64 {
    ((exps[0] as u64) << 32)
        | ((exps[1] as u64) << 24)
        | ((exps[2] as u64) << 16)
        | ((exps[3] as u64) << 8)
        | (exps[4] as u64)
}

impl SymDecomposer {
    pub fn new(m: usize, max_ind_deg: usize, p: u64) -> Self {
        assert!((2..=4).contains(&m));
        // Build elementary symmetric polynomials e_1 .. e_m in x_1 .. x_m
        let mut es = Vec::with_capacity(m);
        for k in 1..=m {
            let mut terms = Vec::new();
            for mask in 0u32..(1u32 << m) {
                if mask.count_ones() as usize == k {
                    let mut e = [0u8; 5];
                    for (i, slot) in e.iter_mut().enumerate().take(m) {
                        if (mask & (1 << i)) != 0 {
                            *slot = 1;
                        }
                    }
                    terms.push((pack_exps(&e), 1u64));
                }
            }
            terms.sort_unstable_by_key(|a| std::cmp::Reverse(a.0));
            es.push(MPoly { nvars: m, terms });
        }

        // Enumerate all e-exponent vectors of total degree <= max_ind_deg incrementally
        let mut full_map: HashMap<[u8; 5], MPoly> = HashMap::new();
        let mut dom_table: HashMap<u64, Vec<(u64, u64)>> = HashMap::new();
        let zero_e = [0u8; 5];
        full_map.insert(zero_e, MPoly::constant(m, 1, p));
        dom_table.insert(0, vec![(0, 1)]);

        fn gen_e_vecs(
            m: usize,
            idx: usize,
            rem: usize,
            cur: &mut [u8; 5],
            out: &mut Vec<[u8; 5]>,
        ) {
            if idx + 1 == m {
                cur[idx] = rem as u8;
                out.push(*cur);
                cur[idx] = 0;
                return;
            }
            for v in 0..=rem {
                cur[idx] = v as u8;
                gen_e_vecs(m, idx + 1, rem - v, cur, out);
            }
            cur[idx] = 0;
        }

        for tot in 1..=max_ind_deg {
            let mut vecs = Vec::new();
            let mut buf = [0u8; 5];
            gen_e_vecs(m, 0, tot, &mut buf, &mut vecs);
            for ev in vecs {
                let first_nz = (0..m).find(|&i| ev[i] > 0).unwrap();
                let mut prev = ev;
                prev[first_nz] -= 1;
                let base_poly = full_map.get(&prev).unwrap();
                let full = base_poly.mul(&es[first_nz], p);
                let mut dom_terms = Vec::new();
                for &(k, v) in &full.terms {
                    let ex = unpack_exps(k);
                    if is_dominant(&ex, m) {
                        dom_terms.push((lex_only_key(&ex), v));
                    }
                }
                dom_table.insert(pack_exps(&ev), dom_terms);
                full_map.insert(ev, full);
            }
        }

        Self { m, p, dom_table }
    }

    /// Express symmetric `f(x_1, ..., x_m)` as `F(e_1, ..., e_m)`.
    pub fn decompose(&self, f: &MPoly) -> MPoly {
        let m = self.m;
        let p = self.p;
        let mut rem: HashMap<u64, u64> = HashMap::new();
        for &(k, v) in &f.terms {
            let ex = unpack_exps(k);
            if is_dominant(&ex, m) {
                rem.insert(lex_only_key(&ex), v);
            }
        }
        let mut out_terms = Vec::new();
        while !rem.is_empty() {
            let (&best_lex, &lc) = rem.iter().max_by_key(|&(lk, _)| *lk).unwrap();
            let lm = unpack_exps(best_lex); // same byte offsets 32,24,16,8,0!
            let mut e_exp = [0u8; 5];
            for i in 0..m {
                let nxt = if i + 1 < m { lm[i + 1] } else { 0 };
                e_exp[i] = lm[i] - nxt;
            }
            let e_key = pack_exps(&e_exp);
            out_terms.push((e_key, lc));
            let sub_dom = self
                .dom_table
                .get(&e_key)
                .expect("e_key within precomputed max_ind_deg");
            for &(dk, dv) in sub_dom {
                let cur = rem.get(&dk).copied().unwrap_or(0);
                let nv = fp_sub(cur, fp_mul(lc, dv, p), p);
                if nv == 0 {
                    rem.remove(&dk);
                } else {
                    rem.insert(dk, nv);
                }
            }
        }
        out_terms.sort_unstable_by_key(|a| std::cmp::Reverse(a.0));
        MPoly {
            nvars: m,
            terms: out_terms,
        }
    }
}

/// Build `E_B^{(1)}(e), ..., E_B^{(m)}(e)` where `E_B^{(k)}(e) = e_k(M_B(x_1), ..., M_B(x_m))`,
/// each of exact unweighted total degree `d = deg(M_B)`.
pub fn build_symmetric_fb_equations(
    mbs: &[MPoly],
    decomp: &SymDecomposer,
    p: u64,
) -> Vec<MPoly> {
    let m = mbs.len();
    let mut out = Vec::with_capacity(m);
    for k in 1..=m {
        let mut ek_mb = MPoly::zero(m);
        for mask in 0u32..(1u32 << m) {
            if mask.count_ones() as usize == k {
                let mut prod = MPoly::constant(m, 1, p);
                for (i, mb_i) in mbs.iter().enumerate() {
                    if (mask & (1 << i)) != 0 {
                        prod = prod.mul(mb_i, p);
                    }
                }
                ek_mb = ek_mb.add(&prod, p);
            }
        }
        out.push(decomp.decompose(&ek_mb));
    }
    out
}

/// Elementary symmetric tuple `(e_1, ..., e_m)` of `(x_1, ..., x_m) mod p`.
pub fn elem_sym_values(xs: &[u64], p: u64) -> Vec<u64> {
    let m = xs.len();
    let mut out = vec![0u64; m];
    for k in 1..=m {
        let mut sum = 0u64;
        for mask in 0u32..(1u32 << m) {
            if mask.count_ones() as usize == k {
                let mut prod = 1u64;
                for (i, &xv) in xs.iter().enumerate() {
                    if (mask & (1 << i)) != 0 {
                        prod = fp_mul(prod, xv % p, p);
                    }
                }
                sum = fp_add(sum, prod, p);
            }
        }
        out[k - 1] = sum;
    }
    out
}

/// Dense random polynomials of exact total degrees `(deg0, d, ..., d)` with uniform non-zero coefficients in `F_p^*`.
pub fn build_semi_regular_random_ctrl(
    m: usize,
    deg0: usize,
    d: usize,
    rng: &mut Rng,
    p: u64,
) -> Vec<MPoly> {
    fn dense_random_poly(m: usize, deg: usize, rng: &mut Rng, p: u64) -> MPoly {
        let mut terms = Vec::new();
        fn rec(
            m: usize,
            idx: usize,
            rem: usize,
            cur: &mut [u8; 5],
            rng: &mut Rng,
            p: u64,
            terms: &mut Vec<(u64, u64)>,
        ) {
            if idx == m {
                terms.push((pack_exps(cur), rng.nonzero_fp(p)));
                return;
            }
            for v in 0..=rem {
                cur[idx] = v as u8;
                rec(m, idx + 1, rem - v, cur, rng, p, terms);
            }
            cur[idx] = 0;
        }
        let mut buf = [0u8; 5];
        rec(m, 0, deg, &mut buf, rng, p, &mut terms);
        terms.sort_unstable_by_key(|a| std::cmp::Reverse(a.0));
        MPoly { nvars: m, terms }
    }

    let mut eqs = Vec::with_capacity(m + 1);
    eqs.push(dense_random_poly(m, deg0, rng, p));
    for _ in 0..m {
        eqs.push(dense_random_poly(m, d, rng, p));
    }
    eqs
}

/// Solve small `n x (n+1)` augmented linear system over `F_p` (returns `None` if singular).
fn solve_linear_fp(mut mat: Vec<Vec<u64>>, p: u64) -> Option<Vec<u64>> {
    let n = mat.len();
    for col in 0..n {
        let piv = (col..n).find(|&r| mat[r][col] != 0)?;
        mat.swap(col, piv);
        let inv = fp_inv(mat[col][col], p);
        for cell in mat[col].iter_mut().take(n + 1).skip(col) {
            *cell = fp_mul(*cell, inv, p);
        }
        let piv_slice = mat[col][col..=n].to_vec();
        for (r, row_r) in mat.iter_mut().enumerate().take(n) {
            if r != col && row_r[col] != 0 {
                let fac = row_r[col];
                for (offset, &pv) in piv_slice.iter().enumerate() {
                    let sub = fp_mul(fac, pv, p);
                    row_r[col + offset] = fp_sub(row_r[col + offset], sub, p);
                }
            }
        }
    }
    Some((0..n).map(|r| mat[r][n]).collect())
}

/// Construct two exact degree-2 curve-derived Riemann-Roch divisor equations `(Q_{RR,1}(e), Q_{RR,2}(e))`
/// from the curve section `A(X) + Y B(X) in L((m+1)O)` vanishing on `Q_1 + ... + Q_m + R_{ref} = O` on `E(F_p)`.
/// Both quadratics evaluate to `0 mod p` at `e^* = elem_sym(x(Q_1), ..., x(Q_m))` and share a non-trivial
/// curve-divisor top linear factor `L_{RR,1}^{top}(e)`, guaranteeing an exact homogeneous syzygy at degree `<= 3`.
pub fn build_planted_rr_quadratics(
    curve: &Curve,
    q_pts: &[(u64, u64)],
    m: usize,
) -> (MPoly, MPoly) {
    let p = curve.p;
    let a = curve.a;
    assert_eq!(q_pts.len(), m);

    // Compute R_ref = -(Q_1 + ... + Q_m)
    let mut sum = Pt::Inf;
    for &(qx, qy) in q_pts {
        sum = curve.add(sum, Pt::Aff(qx, qy));
    }
    let r_ref = match curve.neg(sum) {
        Pt::Aff(rx, ry) => (rx, ry),
        Pt::Inf => panic!("R_ref must be affine"),
    };
    let x_r = r_ref.0;
    let y_r = r_ref.1;
    let xs: Vec<u64> = q_pts.iter().map(|pt| pt.0).collect();
    let e_star = elem_sym_values(&xs, p);

    match m {
        2 => {
            // Secant line through Q_1, Q_2, R_ref in L(3O): y = lam (x - x_R) - y_R
            let (x1, y1) = q_pts[0];
            let (x2, y2) = q_pts[1];
            let lam = if x1 == x2 {
                let num = fp_add(fp_mul(3 % p, fp_mul(x1, x1, p), p), a, p);
                fp_mul(num, fp_inv(fp_add(y1, y1, p), p), p)
            } else {
                fp_mul(fp_sub(y2, y1, p), fp_inv(fp_sub(x2, x1, p), p), p)
            };
            // Curve Vieta identities:
            // L_1(e) = e_2 - x_R e_1 - (2 x_R^2 + a - 2 lam y_R) == 0 (check exact constant at e_star!)
            let e1_v = MPoly::var(2, 0);
            let e2_v = MPoly::var(2, 1);
            // Verify secant slope against R_ref = (x_R, y_R): line through Q_1, Q_2 passes through -R_ref = (x_R, -y_R)
            let c_vieta2 = fp_sub(e_star[1], fp_mul(x_r, e_star[0], p), p);
            let expected_c2 = fp_sub(
                fp_add(fp_mul(2 % p, fp_mul(x_r, x_r, p), p), a, p),
                fp_mul(2 % p, fp_mul(lam, y_r, p), p),
                p,
            );
            debug_assert_eq!(c_vieta2, expected_c2);
            let c_vieta1 = fp_sub(fp_mul(lam, lam, p), x_r, p);
            debug_assert_eq!(e_star[0], c_vieta1);

            // L_1(e) = e_2 - x_R e_1 - c_vieta2 (top form e_2 - x_R e_1, matching Sym_2^{top} = (e_2 - x_R e_1)^2!)
            let l1 = e2_v
                .sub(&e1_v.scale(x_r, p), p)
                .sub(&MPoly::constant(2, c_vieta2, p), p);
            let l2 = e1_v.sub(&MPoly::constant(2, c_vieta1, p), p);
            let q1 = l1.mul(&e2_v.sub(&e1_v.scale(x_r, p), p), p); // top (e_2 - x_R e_1)^2 == Sym_2^{top}!
            let q2 = l1.mul(&l2, p);
            debug_assert_eq!(q1.eval(&e_star, p), 0);
            debug_assert_eq!(q2.eval(&e_star, p), 0);
            (q1, q2)
        }
        3 => {
            // Section X^2 + u_1 X + u_0 + b_0 Y = 0 in L(4O) through Q_1, Q_2, Q_3 (and automatically R_ref)
            let aug: Vec<Vec<u64>> = q_pts
                .iter()
                .map(|&(x, y)| vec![x, 1, y, fp_neg(fp_mul(x, x, p), p)])
                .collect();
            let e1_v = MPoly::var(3, 0);
            let e2_v = MPoly::var(3, 1);
            let e3_v = MPoly::var(3, 2);
            if let Some(sol) = solve_linear_fp(aug, p) {
                let (u1, u0, b0) = (sol[0], sol[1], sol[2]);
                // Verify section vanishes at R_ref!
                let check_r = fp_add(
                    fp_add(
                        fp_add(fp_mul(x_r, x_r, p), fp_mul(u1, x_r, p), p),
                        u0,
                        p,
                    ),
                    fp_mul(b0, y_r, p),
                    p,
                );
                if b0 != 0 && check_r == 0 {
                    // Norm identities from (X^2 + u1 X + u0)^2 - b0^2 (X^3 + a X + b) = (X - x_R)(X^3 - e1 X^2 + e2 X - e3):
                    // L_1(e) = e_1 + x_R + 2*u1 - b0^2 == 0
                    // L_2(e) = e_2 + x_R*e_1 - (u1^2 + 2*u0) == 0
                    let c1 = fp_sub(
                        fp_mul(b0, b0, p),
                        fp_add(x_r, fp_mul(2 % p, u1, p), p),
                        p,
                    );
                    let c2 = fp_add(fp_mul(u1, u1, p), fp_mul(2 % p, u0, p), p);
                    let l1 = e1_v.sub(&MPoly::constant(3, c1, p), p);
                    let l2 = e2_v
                        .add(&e1_v.scale(x_r, p), p)
                        .sub(&MPoly::constant(3, c2, p), p);
                    let l3 = e3_v.sub(&MPoly::constant(3, e_star[2], p), p);
                    let q1 = l2.mul(&l1, p);
                    let q2 = l2.mul(&l3, p);
                    debug_assert_eq!(q1.eval(&e_star, p), 0);
                    debug_assert_eq!(q2.eval(&e_star, p), 0);
                    return (q1, q2);
                }
            }
            // Fallback for repeated-abscissa d < m case: curve divisor hyperplane products through e^*
            let l1 = e2_v
                .add(&e1_v.scale(x_r, p), p)
                .sub(
                    &MPoly::constant(3, fp_add(e_star[1], fp_mul(x_r, e_star[0], p), p), p),
                    p,
                );
            let l2 = e1_v.sub(&MPoly::constant(3, e_star[0], p), p);
            let l3 = e3_v.sub(&MPoly::constant(3, e_star[2], p), p);
            (l1.mul(&l2, p), l1.mul(&l3, p))
        }
        4 => {
            // Section X*Y + a_2 X^2 + a_1 X + a_0 + b_0 Y = 0 in L(5O) through Q_1, Q_2, Q_3, Q_4 (and R_ref)
            let aug: Vec<Vec<u64>> = q_pts
                .iter()
                .map(|&(x, y)| vec![fp_mul(x, x, p), x, 1, y, fp_neg(fp_mul(x, y, p), p)])
                .collect();
            let e1_v = MPoly::var(4, 0);
            let e2_v = MPoly::var(4, 1);
            let e4_v = MPoly::var(4, 3);
            if let Some(sol) = solve_linear_fp(aug, p) {
                let (a2, a1, a0, b0) = (sol[0], sol[1], sol[2], sol[3]);
                let check_r = fp_add(
                    fp_add(
                        fp_add(
                            fp_mul(x_r, y_r, p),
                            fp_mul(a2, fp_mul(x_r, x_r, p), p),
                            p,
                        ),
                        fp_add(fp_mul(a1, x_r, p), a0, p),
                        p,
                    ),
                    fp_mul(b0, y_r, p),
                    p,
                );
                if check_r == 0 {
                    // Norm: (X^3 + a X + b)(X + b_0)^2 - (a_2 X^2 + a_1 X + a_0)^2 = (X - x_R)(X^4 - e_1 X^3 + e_2 X^2 - e_3 X + e_4)
                    // X^4 coeff: 2 b_0 - a_2^2 = -(e_1 + x_R)  =>  e_1 = a_2^2 - 2 b_0 - x_R
                    // X^3 coeff: b_0^2 + a - 2 a_2 a_1 = e_2 + x_R e_1
                    let c1 = fp_sub(
                        fp_sub(fp_mul(a2, a2, p), fp_mul(2 % p, b0, p), p),
                        x_r,
                        p,
                    );
                    let c2 = fp_sub(
                        fp_add(fp_mul(b0, b0, p), a, p),
                        fp_mul(2 % p, fp_mul(a2, a1, p), p),
                        p,
                    );
                    if e_star[0] == c1 && fp_add(e_star[1], fp_mul(x_r, e_star[0], p), p) == c2 {
                        let l_rr1 = e2_v
                            .add(&e1_v.scale(x_r, p), p)
                            .sub(&MPoly::constant(4, c2, p), p);
                        let l_rr2 = e1_v.sub(&MPoly::constant(4, c1, p), p);
                        let l_rr4 = e4_v.sub(&MPoly::constant(4, e_star[3], p), p);
                        let q1 = l_rr1.mul(&l_rr2, p);
                        let q2 = l_rr1.mul(&l_rr4, p);
                        debug_assert_eq!(q1.eval(&e_star, p), 0);
                        debug_assert_eq!(q2.eval(&e_star, p), 0);
                        return (q1, q2);
                    }
                }
            }
            let l1 = e2_v
                .add(&e1_v.scale(x_r, p), p)
                .sub(
                    &MPoly::constant(4, fp_add(e_star[1], fp_mul(x_r, e_star[0], p), p), p),
                    p,
                );
            let l2 = e1_v.sub(&MPoly::constant(4, e_star[0], p), p);
            let l4 = e4_v.sub(&MPoly::constant(4, e_star[3], p), p);
            (l1.mul(&l2, p), l1.mul(&l4, p))
        }
        _ => panic!("unsupported arity m={m}"),
    }
}
