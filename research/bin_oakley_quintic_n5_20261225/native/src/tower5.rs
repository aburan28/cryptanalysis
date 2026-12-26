#![forbid(unsafe_code)]
#![allow(clippy::needless_range_loop, clippy::wrong_self_convention)]

/// Small characteristic-2 base field GF(2^p) for p in {2, 3, 4, 5, 8}
/// and quintic extension tower F_{2^{5p}} = F_{2^p}[t] / (f_5(t)).
#[derive(Clone, Copy, Debug)]
pub struct Gf2p {
    pub p: usize,
    pub mod_poly: u32,
}

impl Gf2p {
    pub fn new(p: usize) -> Self {
        let mod_poly = match p {
            2 => 0b111,        // x^2 + x + 1
            3 => 0b1011,       // x^3 + x + 1
            4 => 0b10011,      // x^4 + x + 1 (matches msolve 2^4)
            5 => 0b100101,     // x^5 + x^2 + 1
            8 => 0b100011011,  // x^8 + x^4 + x^3 + x + 1 (matches msolve 2^8)
            _ => panic!("unsupported p={p}"),
        };
        Self { p, mod_poly }
    }

    #[inline]
    pub fn mul(&self, mut a: u32, mut b: u32) -> u32 {
        let mut r = 0u32;
        let top = 1u32 << self.p;
        for _ in 0..self.p {
            if (b & 1) != 0 {
                r ^= a;
            }
            b >>= 1;
            a <<= 1;
            if (a & top) != 0 {
                a ^= self.mod_poly;
            }
        }
        r
    }

    #[inline]
    pub fn sq(&self, a: u32) -> u32 {
        self.mul(a, a)
    }

    pub fn inv(&self, a: u32) -> u32 {
        assert!(a != 0, "inv(0) in GF(2^p)");
        let mut res = 1u32;
        let mut cur = a;
        for _ in 1..self.p {
            cur = self.sq(cur);
            res = self.mul(res, cur);
        }
        res
    }
}

/// Element of F_{2^{5p}} = F_{2^p}[t] / (t^5 + c2*t^2 + c1*t + c0).
pub type Ext5 = [u32; 5];
pub const EXT5_ZERO: Ext5 = [0; 5];
pub const EXT5_ONE: Ext5 = [1, 0, 0, 0, 0];

#[derive(Clone, Copy, Debug)]
pub struct Tower5 {
    pub base: Gf2p,
    /// Irreducible monic quintic f(t) = t^5 + red[4]*t^4 + ... + red[0].
    pub red: Ext5,
}

impl Tower5 {
    pub fn new(p: usize) -> Self {
        let base = Gf2p::new(p);
        // For p in {2, 3, 4, 8}, gcd(5, p) = 1 so t^5 + t^2 + 1 is irreducible over F_{2^p}.
        // For p = 5, find the smallest c0 in F_{2^5} such that t^5 + t + c0 is irreducible!
        if !p.is_multiple_of(5) {
            let t = Self {
                base,
                red: [1, 0, 1, 0, 0], // t^5 + t^2 + 1
            };
            debug_assert!(t.is_irreducible());
            return t;
        }
        for c2 in [0u32, 1, 2] {
            for c1 in [0u32, 1, 2] {
                if c2 == 0 && c1 == 0 {
                    continue;
                }
                for c0 in 1..(1u32 << p) {
                    let cand = Self {
                        base,
                        red: [c0, c1, c2, 0, 0],
                    };
                    if cand.is_irreducible() {
                        return cand;
                    }
                }
            }
        }
        panic!("no irreducible quintic found for p={p}");
    }

    pub fn m(&self) -> usize {
        5 * self.base.p
    }

    #[inline]
    pub fn add(&self, a: Ext5, b: Ext5) -> Ext5 {
        [
            a[0] ^ b[0],
            a[1] ^ b[1],
            a[2] ^ b[2],
            a[3] ^ b[3],
            a[4] ^ b[4],
        ]
    }

    pub fn mul(&self, a: Ext5, b: Ext5) -> Ext5 {
        let mut prod = [0u32; 9];
        for i in 0..5 {
            if a[i] == 0 {
                continue;
            }
            for j in 0..5 {
                if b[j] == 0 {
                    continue;
                }
                prod[i + j] ^= self.base.mul(a[i], b[j]);
            }
        }
        for k in (5..9).rev() {
            let c = prod[k];
            if c == 0 {
                continue;
            }
            for i in 0..5 {
                if self.red[i] != 0 {
                    prod[k - 5 + i] ^= self.base.mul(c, self.red[i]);
                }
            }
        }
        [prod[0], prod[1], prod[2], prod[3], prod[4]]
    }

    #[inline]
    pub fn sq(&self, a: Ext5) -> Ext5 {
        self.mul(a, a)
    }

    pub fn mul_scalar(&self, a: Ext5, s: u32) -> Ext5 {
        [
            self.base.mul(a[0], s),
            self.base.mul(a[1], s),
            self.base.mul(a[2], s),
            self.base.mul(a[3], s),
            self.base.mul(a[4], s),
        ]
    }

    pub fn embed_base(&self, x: u32) -> Ext5 {
        [x, 0, 0, 0, 0]
    }

    pub fn is_in_base(&self, a: Ext5) -> bool {
        a[1] == 0 && a[2] == 0 && a[3] == 0 && a[4] == 0
    }

    pub fn pow_2k(&self, mut a: Ext5, k: usize) -> Ext5 {
        for _ in 0..k {
            a = self.sq(a);
        }
        a
    }

    pub fn inv(&self, a: Ext5) -> Ext5 {
        assert!(a != EXT5_ZERO, "inv(0) in Tower5");
        // a^(2^(5p) - 2)
        let mut res = EXT5_ONE;
        let mut cur = a;
        for _ in 1..self.m() {
            cur = self.sq(cur);
            res = self.mul(res, cur);
        }
        res
    }

    pub fn sqrt(&self, a: Ext5) -> Ext5 {
        self.pow_2k(a, self.m() - 1)
    }

    pub fn trace_f2(&self, a: Ext5) -> u8 {
        let mut acc = a;
        let mut cur = a;
        for _ in 1..self.m() {
            cur = self.sq(cur);
            acc = self.add(acc, cur);
        }
        (acc[0] & 1) as u8
    }

    pub fn to_bits(&self, a: Ext5) -> u64 {
        let mut out = 0u64;
        for i in 0..5 {
            out |= (a[i] as u64) << (i * self.base.p);
        }
        out
    }

    pub fn from_bits(&self, bits: u64) -> Ext5 {
        let mask = (1u64 << self.base.p) - 1;
        let mut out = EXT5_ZERO;
        for i in 0..5 {
            out[i] = ((bits >> (i * self.base.p)) & mask) as u32;
        }
        out
    }

    /// Solve z^2 + z = c over F_{2^{5p}} (works for both odd and even 5p via F_2 linear algebra!).
    pub fn solve_artin_schreier(&self, c: Ext5) -> Option<Ext5> {
        if self.trace_f2(c) != 0 {
            return None;
        }
        let m = self.m();
        // Build m x (m+1) system over F_2 for L(z) = z^2 + z = c
        let mut rows = vec![0u64; m];
        for col in 0..m {
            let e = self.from_bits(1u64 << col);
            let img = self.to_bits(self.add(self.sq(e), e));
            for r in 0..m {
                if ((img >> r) & 1) != 0 {
                    rows[r] |= 1u64 << col;
                }
            }
        }
        let rhs = self.to_bits(c);
        for r in 0..m {
            if ((rhs >> r) & 1) != 0 {
                rows[r] |= 1u64 << m;
            }
        }
        // Gaussian elimination
        let mut piv_col = vec![None; m];
        let mut row_idx = 0usize;
        for col in 0..m {
            if let Some(p) = (row_idx..m).find(|&r| ((rows[r] >> col) & 1) != 0) {
                rows.swap(row_idx, p);
                let prow = rows[row_idx];
                for (r, rv) in rows.iter_mut().enumerate() {
                    if r != row_idx && ((*rv >> col) & 1) != 0 {
                        *rv ^= prow;
                    }
                }
                piv_col[row_idx] = Some(col);
                row_idx += 1;
            }
        }
        for r in row_idx..m {
            if ((rows[r] >> m) & 1) != 0 {
                return None;
            }
        }
        let mut z_bits = 0u64;
        for r in 0..row_idx {
            if let Some(col) = piv_col[r] {
                if ((rows[r] >> m) & 1) != 0 {
                    z_bits |= 1u64 << col;
                }
            }
        }
        let z = self.from_bits(z_bits);
        debug_assert_eq!(self.add(self.sq(z), z), c);
        Some(z)
    }

    /// Rabin irreducibility test of degree-5 polynomial f over F_{2^p}.
    pub fn is_irreducible(&self) -> bool {
        let t: Ext5 = [0, 1, 0, 0, 0];
        let p = self.base.p;
        // t^(q^5) == t
        if self.pow_2k(t, 5 * p) != t {
            return false;
        }
        // gcd(t^(q^1) - t, f) == 1 and gcd(t^(q^2) - t, f) == 1 (5 is prime so d=1 suffices; checking d=1,2)
        let f_poly: Vec<u32> = vec![
            self.red[0],
            self.red[1],
            self.red[2],
            self.red[3],
            self.red[4],
            1,
        ];
        for d in [1usize, 2] {
            let td = self.add(self.pow_2k(t, d * p), t);
            let h: Vec<u32> = td.to_vec();
            let g = poly_gcd_gf2p(&self.base, &f_poly, &h);
            if g.len() != 1 {
                return false;
            }
        }
        true
    }
}

fn poly_trim(p: &mut Vec<u32>) {
    while p.last() == Some(&0) {
        p.pop();
    }
}

fn poly_gcd_gf2p(f: &Gf2p, a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    poly_trim(&mut x);
    poly_trim(&mut y);
    while !y.is_empty() {
        let dy = y.len() - 1;
        let inv_ly = f.inv(y[dy]);
        while x.len() >= y.len() {
            let dx = x.len() - 1;
            let coef = f.mul(x[dx], inv_ly);
            let shift = dx - dy;
            for i in 0..=dy {
                x[shift + i] ^= f.mul(coef, y[i]);
            }
            poly_trim(&mut x);
        }
        std::mem::swap(&mut x, &mut y);
    }
    x
}

/// Elliptic curve y^2 + xy = x^3 + b over F_{2^{5p}} (a = 0, matching RFC 2409 Oakley).
#[derive(Clone, Copy, Debug)]
pub struct Tower5Curve {
    pub tower: Tower5,
    pub b: Ext5,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum T5Pt {
    Inf,
    Aff(Ext5, Ext5),
}

impl Tower5Curve {
    pub fn on_curve(&self, pt: T5Pt) -> bool {
        match pt {
            T5Pt::Inf => true,
            T5Pt::Aff(x, y) => {
                let t = &self.tower;
                let lhs = t.add(t.sq(y), t.mul(x, y));
                let rhs = t.add(t.mul(t.sq(x), x), self.b);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: T5Pt) -> T5Pt {
        match pt {
            T5Pt::Inf => T5Pt::Inf,
            T5Pt::Aff(x, y) => T5Pt::Aff(x, self.tower.add(x, y)),
        }
    }

    pub fn lift_x(&self, x: Ext5) -> Option<T5Pt> {
        let t = &self.tower;
        if x == EXT5_ZERO {
            let y = t.sqrt(self.b);
            return Some(T5Pt::Aff(x, y));
        }
        let rhs = t.add(x, t.mul(self.b, t.inv(t.sq(x))));
        let z = t.solve_artin_schreier(rhs)?;
        let y = t.mul(z, x);
        let p = T5Pt::Aff(x, y);
        debug_assert!(self.on_curve(p));
        Some(p)
    }

    pub fn add(&self, p: T5Pt, q: T5Pt) -> T5Pt {
        let t = &self.tower;
        match (p, q) {
            (T5Pt::Inf, r) | (r, T5Pt::Inf) => r,
            (T5Pt::Aff(x1, y1), T5Pt::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 != y2 || x1 == EXT5_ZERO {
                        return T5Pt::Inf;
                    }
                    let lam = t.add(x1, t.mul(y1, t.inv(x1)));
                    let x3 = t.add(t.sq(lam), lam);
                    let y3 = t.add(t.sq(x1), t.mul(t.add(lam, EXT5_ONE), x3));
                    T5Pt::Aff(x3, y3)
                } else {
                    let lam = t.mul(t.add(y1, y2), t.inv(t.add(x1, x2)));
                    let x3 = t.add(t.add(t.sq(lam), lam), t.add(x1, x2));
                    let y3 = t.add(t.add(t.mul(lam, t.add(x1, x3)), x3), y1);
                    T5Pt::Aff(x3, y3)
                }
            }
        }
    }

    /// Evaluate S_3(x1, x2, x3) = x1^2 x2^2 + x1^2 x3^2 + x2^2 x3^2 + x1 x2 x3 + b.
    pub fn eval_s3(&self, x1: Ext5, x2: Ext5, x3: Ext5) -> Ext5 {
        let t = &self.tower;
        let x1_2 = t.sq(x1);
        let x2_2 = t.sq(x2);
        let x3_2 = t.sq(x3);
        let t1 = t.mul(x1_2, x2_2);
        let t2 = t.mul(x1_2, x3_2);
        let t3 = t.mul(x2_2, x3_2);
        let t4 = t.mul(t.mul(x1, x2), x3);
        t.add(t.add(t.add(t1, t2), t.add(t3, t4)), self.b)
    }

    /// Collect all liftable factor-base points {P : x(P) in V}.
    /// For subfield base V = F_{2^p}, pass None; for random p-dim subspace, pass Some(basis).
    pub fn factor_base_points(&self, subspace_basis: Option<&[Ext5]>) -> Vec<(u32, T5Pt)> {
        let p = self.tower.base.p;
        let sz = 1usize << p;
        let mut pts = Vec::new();
        for idx in 1..sz {
            let x = match subspace_basis {
                None => self.tower.embed_base(idx as u32),
                Some(basis) => {
                    let mut acc = EXT5_ZERO;
                    for (j, &bv) in basis.iter().enumerate() {
                        if ((idx >> j) & 1) != 0 {
                            acc = self.tower.add(acc, bv);
                        }
                    }
                    acc
                }
            };
            if let Some(pt) = self.lift_x(x) {
                pts.push((idx as u32, pt));
            }
        }
        pts
    }

    /// Verify if a 5-tuple of x-coordinates (x1..x5) admits signs eps_i in {+1,-1} summing to R!
    pub fn verify_k_decomp(&self, xs: &[Ext5], target_r: T5Pt) -> bool {
        let mut lifted = Vec::with_capacity(xs.len());
        for &x in xs {
            let Some(p) = self.lift_x(x) else {
                return false;
            };
            lifted.push(p);
        }
        let k = lifted.len();
        for mask in 0..(1usize << k) {
            let mut sum = T5Pt::Inf;
            for (i, &p) in lifted.iter().enumerate() {
                let term = if ((mask >> i) & 1) != 0 {
                    self.neg(p)
                } else {
                    p
                };
                sum = self.add(sum, term);
            }
            if sum == target_r {
                return true;
            }
        }
        false
    }

    /// Exact exhaustive check whether target_r decomposes as sum of 5 (not necessarily distinct)
    /// signed points from fb_pts (fast for p = 2, 3 via MITM 3 + 2!).
    pub fn has_n5_decomposition_mitm(&self, fb_pts: &[(u32, T5Pt)], target_r: T5Pt) -> bool {
        use std::collections::HashSet;
        let mut signed = Vec::with_capacity(fb_pts.len() * 2);
        for &(_, p) in fb_pts {
            signed.push(p);
            signed.push(self.neg(p));
        }
        // Build set of R - (Q1 + Q2)
        let mut rhs_set: HashSet<(Ext5, Ext5)> = HashSet::new();
        for &q1 in &signed {
            for &q2 in &signed {
                let s = self.add(target_r, self.neg(self.add(q1, q2)));
                if let T5Pt::Aff(x, y) = s {
                    rhs_set.insert((x, y));
                }
            }
        }
        // Scan Q3 + Q4 + Q5 (unordered indices i <= j <= k)
        let n = signed.len();
        for i in 0..n {
            for j in i..n {
                let s2 = self.add(signed[i], signed[j]);
                for k in j..n {
                    let s3 = self.add(s2, signed[k]);
                    if let T5Pt::Aff(x, y) = s3 {
                        if rhs_set.contains(&(x, y)) {
                            return true;
                        }
                    }
                }
            }
        }
        false
    }

    /// Exact exhaustive check for n = 3 decomposition from fb_pts (fast for p = 2..5 via MITM 2 + 1).
    pub fn has_n3_decomposition_mitm(&self, fb_pts: &[(u32, T5Pt)], target_r: T5Pt) -> bool {
        use std::collections::HashSet;
        let mut signed = Vec::with_capacity(fb_pts.len() * 2);
        for &(_, p) in fb_pts {
            signed.push(p);
            signed.push(self.neg(p));
        }
        let mut rhs_set: HashSet<(Ext5, Ext5)> = HashSet::new();
        for &q1 in &signed {
            let s = self.add(target_r, self.neg(q1));
            if let T5Pt::Aff(x, y) = s {
                rhs_set.insert((x, y));
            }
        }
        let n = signed.len();
        for i in 0..n {
            for j in i..n {
                let s2 = self.add(signed[i], signed[j]);
                if let T5Pt::Aff(x, y) = s2 {
                    if rhs_set.contains(&(x, y)) {
                        return true;
                    }
                }
            }
        }
        false
    }
}

/// Simple deterministic SplitMix64 PRNG (zero deps).
#[derive(Clone, Copy, Debug)]
pub struct Rng64(pub u64);

impl Rng64 {
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    pub fn next_usize(&mut self, bound: usize) -> usize {
        (self.next_u64() as usize) % bound
    }
}

/// Deterministic Oakley-like sibling curve over F_{2^{5p}} with non-subfield b (and b not in F_{2^5})
/// and at least 2 liftable subfield factor-base points.
pub fn make_oakley_sibling(p: usize) -> Tower5Curve {
    let tower = Tower5::new(p);
    let q = 1u32 << p;
    for c0 in 1..q {
        for c1 in 1..q {
            let b: Ext5 = [c0, c1, (1u32 << (p - 1)) | 1, 0, 1];
            if tower.is_in_base(b) || tower.pow_2k(b, 5) == b {
                continue;
            }
            let curve = Tower5Curve { tower, b };
            if curve.factor_base_points(None).len() >= 2 {
                return curve;
            }
        }
    }
    panic!("no valid Oakley sibling curve found for p={p}");
}

/// Generate a full-rank random p-dimensional F_2-subspace of F_{2^{5p}}.
pub fn make_random_subspace(tower: &Tower5, rng: &mut Rng64) -> Vec<Ext5> {
    let p = tower.base.p;
    let m = tower.m();
    let mask = (1u64 << m) - 1;
    let mut basis_raw: Vec<Ext5> = Vec::with_capacity(p);
    let mut reduced: Vec<(usize, u64)> = Vec::new();
    let mut guard = 0usize;
    while basis_raw.len() < p {
        guard += 1;
        assert!(guard < 10_000, "failed to sample full-rank subspace");
        let cand_bits = rng.next_u64() & mask;
        if cand_bits == 0 {
            continue;
        }
        let mut v = cand_bits;
        for &(piv, rv) in &reduced {
            if ((v >> piv) & 1) != 0 {
                v ^= rv;
            }
        }
        if v != 0 {
            let piv = 63 - v.leading_zeros() as usize;
            reduced.push((piv, v));
            basis_raw.push(tower.from_bits(cand_bits));
        }
    }
    basis_raw
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_tower5_irreducible_all_rungs() {
        for p in [2, 3, 4, 5, 8] {
            let t = Tower5::new(p);
            assert!(t.is_irreducible(), "tower5 irreducible for p={p}");
            let a = [1, 1, 0, 1, 1];
            let inv_a = t.inv(a);
            assert_eq!(t.mul(a, inv_a), EXT5_ONE);
        }
    }

    #[test]
    fn test_s3_identity_on_tower5_curve() {
        for p in [2, 3, 4] {
            let curve = make_oakley_sibling(p);
            let fb = curve.factor_base_points(None);
            assert!(fb.len() >= 2);
            let p1 = fb[0].1;
            let p2 = fb[1].1;
            let p3 = curve.neg(curve.add(p1, p2));
            if let (T5Pt::Aff(x1, _), T5Pt::Aff(x2, _), T5Pt::Aff(x3, _)) = (p1, p2, p3) {
                assert_eq!(curve.eval_s3(x1, x2, x3), EXT5_ZERO);
            }
        }
    }
}
