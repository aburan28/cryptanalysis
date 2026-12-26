//! Exact prime-field arithmetic, deterministic SplitMix64 PRNG, Weierstrass curve arithmetic,
//! Miller chord-line functions, Berlekamp-Massey over F_p, and exact GF(q) linear algebra.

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

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        debug_assert!(upper > 0);
        self.next_u64() % upper
    }

    pub fn gen_usize(&mut self, upper: usize) -> usize {
        (self.gen_range(upper as u64)) as usize
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
pub fn neg_mod(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod(res, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn inv_mod(a: u64, p: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(p), "inversion of zero mod {p}");
    pow_mod(a % p, p - 2, p)
}

pub fn is_qr(a: u64, p: u64) -> bool {
    let a = a % p;
    if a == 0 {
        return true;
    }
    pow_mod(a, (p - 1) / 2, p) == 1
}

/// Square root mod p for p = 3 (mod 4), returning None if non-residue.
pub fn sqrt_mod_3mod4(a: u64, p: u64) -> Option<u64> {
    debug_assert_eq!(p % 4, 3);
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    let r = pow_mod(a, (p + 1) / 4, p);
    if mul_mod(r, r, p) == a {
        Some(r)
    } else {
        None
    }
}

/// Tonelli-Shanks square root mod odd prime p.
pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if pow_mod(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) / 4, p));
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
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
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

/// Exact multiplicative order of `a` modulo prime `n`.
pub fn mult_order_mod_prime(a: u64, n: u64) -> u64 {
    let mut phi = n - 1;
    let mut factors = Vec::new();
    let mut f = 2u64;
    while f * f <= phi {
        if phi.is_multiple_of(f) {
            factors.push(f);
            while phi.is_multiple_of(f) {
                phi /= f;
            }
        }
        f += 1;
    }
    if phi > 1 {
        factors.push(phi);
    }
    let mut order = n - 1;
    for q in factors {
        while order.is_multiple_of(q) && pow_mod(a % n, order / q, n) == 1 {
            order /= q;
        }
    }
    order
}

/// Exact Berlekamp-Massey linear complexity over F_p.
pub fn berlekamp_massey(seq: &[u64], p: u64) -> usize {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_scalar = 1u64;

    for n in 0..seq.len() {
        let mut d = seq[n] % p;
        for i in 1..=l {
            d = add_mod(d, mul_mod(c[i], seq[n - i], p), p);
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            let coef = mul_mod(d, inv_mod(b_scalar, p), p);
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for i in 0..b.len() {
                let term = mul_mod(coef, b[i], p);
                c[i + m] = sub_mod(c[i + m], term, p);
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = t;
                b_scalar = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    l
}

/// Exact Gaussian elimination rank of a dense matrix over GF(mod_p).
pub fn dense_rank_mod(mut mat: Vec<Vec<u64>>, mod_p: u64) -> usize {
    if mat.is_empty() {
        return 0;
    }
    let rows = mat.len();
    let cols = mat[0].len();
    let mut rank = 0usize;
    for col in 0..cols {
        let mut piv = None;
        for (r, row) in mat.iter().enumerate().skip(rank) {
            if row[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(p_row) = piv else { continue };
        mat.swap(rank, p_row);
        let inv_p = inv_mod(mat[rank][col], mod_p);
        let piv_vals: Vec<u64> = mat[rank][col..cols]
            .iter()
            .map(|&v| mul_mod(v, inv_p, mod_p))
            .collect();
        mat[rank][col..cols].copy_from_slice(&piv_vals);
        for row in mat.iter_mut().take(rows).skip(rank + 1) {
            let f = row[col];
            if f != 0 {
                for (dst, &pv) in row[col..cols].iter_mut().zip(piv_vals.iter()) {
                    *dst = sub_mod(*dst, mul_mod(f, pv, mod_p), mod_p);
                }
            }
        }
        rank += 1;
        if rank == rows {
            break;
        }
    }
    rank
}

/// Exact sparse-row Gaussian elimination rank over GF(mod_p).
/// Each row is a sorted `Vec<(usize, u64)>` with nonzero values mod `mod_p`.
pub fn sparse_rank_mod(rows: &[Vec<(usize, u64)>], mod_p: u64) -> usize {
    use std::collections::BTreeMap;
    let mut pivots: BTreeMap<usize, Vec<(usize, u64)>> = BTreeMap::new();
    for raw in rows {
        let mut cur: BTreeMap<usize, u64> = BTreeMap::new();
        for &(c, v) in raw {
            let v = v % mod_p;
            if v != 0 {
                let e = cur.entry(c).or_insert(0);
                *e = add_mod(*e, v, mod_p);
                if *e == 0 {
                    cur.remove(&c);
                }
            }
        }
        while let Some((&lead_col, &lead_val)) = cur.iter().next() {
            if let Some(piv_row) = pivots.get(&lead_col) {
                for &(pc, pv) in piv_row {
                    let sub = mul_mod(lead_val, pv, mod_p);
                    let e = cur.entry(pc).or_insert(0);
                    *e = sub_mod(*e, sub, mod_p);
                    if *e == 0 {
                        cur.remove(&pc);
                    }
                }
            } else {
                let inv_l = inv_mod(lead_val, mod_p);
                let norm: Vec<(usize, u64)> = cur
                    .into_iter()
                    .map(|(c, v)| (c, mul_mod(v, inv_l, mod_p)))
                    .collect();
                pivots.insert(lead_col, norm);
                break;
            }
        }
    }
    pivots.len()
}

/// Solve homogeneous system `M x = 0 mod mod_p` for one nonzero kernel vector (if nullity >= 1).
pub fn dense_right_kernel_one(mut mat: Vec<Vec<u64>>, cols: usize, mod_p: u64) -> Option<Vec<u64>> {
    let rows = mat.len();
    let mut piv_cols = Vec::new();
    let mut rank = 0usize;
    for col in 0..cols {
        let mut piv = None;
        for (r, row) in mat.iter().enumerate().skip(rank) {
            if row[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(p_row) = piv else { continue };
        mat.swap(rank, p_row);
        let inv_p = inv_mod(mat[rank][col], mod_p);
        for v in &mut mat[rank][col..cols] {
            *v = mul_mod(*v, inv_p, mod_p);
        }
        let piv_row = mat[rank].clone();
        for (r, row) in mat.iter_mut().enumerate().take(rows) {
            if r != rank && row[col] != 0 {
                let f = row[col];
                for c in col..cols {
                    row[c] = sub_mod(row[c], mul_mod(f, piv_row[c], mod_p), mod_p);
                }
            }
        }
        piv_cols.push(col);
        rank += 1;
        if rank == rows {
            break;
        }
    }
    let mut is_piv = vec![false; cols];
    for &c in &piv_cols {
        is_piv[c] = true;
    }
    let free_col = (0..cols).find(|&c| !is_piv[c])?;
    let mut x = vec![0u64; cols];
    x[free_col] = 1;
    for (r, &pc) in piv_cols.iter().enumerate() {
        x[pc] = neg_mod(mat[r][free_col], mod_p);
    }
    Some(x)
}

/// Short Weierstrass curve E(F_p): y^2 = x^3 + a x + b.
#[derive(Clone, Copy, Debug)]
pub struct WeierstrassCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum WPoint {
    Inf,
    Aff(u64, u64),
}

impl WeierstrassCurve {
    pub fn is_on_curve(&self, pt: WPoint) -> bool {
        match pt {
            WPoint::Inf => true,
            WPoint::Aff(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: WPoint) -> WPoint {
        match pt {
            WPoint::Inf => WPoint::Inf,
            WPoint::Aff(x, y) => WPoint::Aff(x, neg_mod(y, self.p)),
        }
    }

    pub fn add(&self, p1: WPoint, p2: WPoint) -> WPoint {
        match (p1, p2) {
            (WPoint::Inf, q) | (q, WPoint::Inf) => q,
            (WPoint::Aff(x1, y1), WPoint::Aff(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return WPoint::Inf;
                    }
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, p), p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let lam = mul_mod(num, inv_mod(den, p), p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    WPoint::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let lam = mul_mod(num, inv_mod(den, p), p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    WPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: WPoint) -> WPoint {
        let mut acc = WPoint::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn find_generator(&self) -> WPoint {
        for x in 1..self.p {
            let x2 = mul_mod(x, x, self.p);
            let rhs = add_mod(
                add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = sqrt_mod(rhs, self.p) {
                if y != 0 {
                    let pt = WPoint::Aff(x, y);
                    if self.mul(self.n, pt) == WPoint::Inf {
                        return pt;
                    }
                }
            }
        }
        panic!("no generator found for Weierstrass curve");
    }

    /// Exact Miller chord-and-tangent line function ell_{P, Q}(R) in F_p^* for P, Q, R affine
    /// with P + Q != O and R not on the line through P, Q.
    pub fn miller_line(&self, p1: WPoint, p2: WPoint, r: WPoint) -> u64 {
        let (WPoint::Aff(x1, y1), WPoint::Aff(x2, y2), WPoint::Aff(xr, yr)) = (p1, p2, r) else {
            panic!("miller_line requires affine points");
        };
        let p = self.p;
        let lam = if x1 == x2 {
            debug_assert!(add_mod(y1, y2, p) != 0);
            let num = add_mod(mul_mod(3, mul_mod(x1, x1, p), p), self.a, p);
            let den = add_mod(y1, y1, p);
            mul_mod(num, inv_mod(den, p), p)
        } else {
            let num = sub_mod(y2, y1, p);
            let den = sub_mod(x2, x1, p);
            mul_mod(num, inv_mod(den, p), p)
        };
        sub_mod(sub_mod(yr, y1, p), mul_mod(lam, sub_mod(xr, x1, p), p), p)
    }

    /// Exact Miller function ratio g_{P, Q}(R) = ell_{P, Q}(R) / (x_R - x_{P+Q}) in F_p^*.
    pub fn miller_ratio(&self, p1: WPoint, p2: WPoint, r: WPoint) -> u64 {
        let ell = self.miller_line(p1, p2, r);
        let sum = self.add(p1, p2);
        let (WPoint::Aff(xs, _), WPoint::Aff(xr, _)) = (sum, r) else {
            panic!("miller_ratio requires affine P+Q and R");
        };
        let vert = sub_mod(xr, xs, self.p);
        mul_mod(ell, inv_mod(vert, self.p), self.p)
    }
}
