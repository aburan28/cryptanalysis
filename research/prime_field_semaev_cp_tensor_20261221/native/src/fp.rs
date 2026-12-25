//! Prime-field arithmetic with exact operation counters, RREF rank over F_p,
//! Karatsuba polynomial arithmetic, and Bostan-Lecerf-Schost transposed
//! subproduct-tree multipoint evaluation.

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Ops {
    pub field_adds: u64,
    pub field_muls: u64,
    pub field_inversions: u64,
}

impl Ops {
    pub fn charged_field_ops(&self) -> u64 {
        self.field_adds + self.field_muls + self.field_inversions
    }

    pub fn add_assign(&mut self, other: &Self) {
        self.field_adds += other.field_adds;
        self.field_muls += other.field_muls;
        self.field_inversions += other.field_inversions;
    }
}

#[derive(Clone, Debug)]
pub struct CounterField {
    pub p: u64,
    pub ops: Ops,
}

impl CounterField {
    pub fn new(p: u64) -> Self {
        assert!(p > 3, "CounterField requires prime p > 3");
        Self {
            p,
            ops: Ops::default(),
        }
    }

    #[inline]
    pub fn add(&mut self, a: u64, b: u64) -> u64 {
        self.ops.field_adds += 1;
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }

    #[inline]
    pub fn sub(&mut self, a: u64, b: u64) -> u64 {
        self.ops.field_adds += 1;
        if a >= b { a - b } else { a + self.p - b }
    }

    #[inline]
    pub fn neg(&mut self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.ops.field_adds += 1;
            self.p - a
        }
    }

    #[inline]
    pub fn mul(&mut self, a: u64, b: u64) -> u64 {
        self.ops.field_muls += 1;
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    pub fn pow(&mut self, mut a: u64, mut e: u64) -> u64 {
        let mut out = 1u64;
        while e > 0 {
            if e & 1 == 1 {
                out = self.mul(out, a);
            }
            e >>= 1;
            if e > 0 {
                a = self.mul(a, a);
            }
        }
        out
    }

    pub fn inv(&mut self, a: u64) -> u64 {
        assert_ne!(a, 0, "division by zero in F_p");
        self.ops.field_inversions += 1;
        // Single inversion primitive charged as 1 inversion + Fermat chain muls,
        // matching suite/src/cryptanalysis/prime_split_graph.rs::CounterField::inv.
        self.pow(a, self.p - 2)
    }

    /// Montgomery's simultaneous inversion of nonzero slice entries.
    /// Zero entries are left as 0 so callers can mask degeneracies cleanly.
    pub fn batch_inv(&mut self, vals: &[u64]) -> Vec<u64> {
        let n = vals.len();
        let mut out = vec![0u64; n];
        let mut prefix = Vec::with_capacity(n);
        let mut acc = 1u64;
        let mut nz_indices = Vec::with_capacity(n);
        for (idx, &v) in vals.iter().enumerate() {
            if v != 0 {
                prefix.push(acc);
                nz_indices.push(idx);
                if acc == 1 {
                    acc = v;
                } else {
                    acc = self.mul(acc, v);
                }
            }
        }
        if nz_indices.is_empty() {
            return out;
        }
        let mut inv_acc = self.inv(acc);
        for k in (0..nz_indices.len()).rev() {
            let idx = nz_indices[k];
            let pref = prefix[k];
            let inv_v = if pref == 1 {
                inv_acc
            } else {
                self.mul(inv_acc, pref)
            };
            out[idx] = inv_v;
            if k > 0 {
                inv_acc = self.mul(inv_acc, vals[idx]);
            }
        }
        out
    }

    /// Tonelli-Shanks square root over odd prime F_p; returns Some(r) with r <= p - r.
    pub fn sqrt(&mut self, a: u64) -> Option<u64> {
        if a == 0 {
            return Some(0);
        }
        let legendre = self.pow(a, (self.p - 1) / 2);
        if legendre != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            let r = self.pow(a, (self.p + 1) / 4);
            let r_alt = self.p - r;
            return Some(r.min(r_alt));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        let mut z = 2u64;
        while self.pow(z, (self.p - 1) / 2) != self.p - 1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, q.div_ceil(2));
        while t != 1 {
            let mut i = 1u32;
            let mut tt = self.mul(t, t);
            while tt != 1 {
                tt = self.mul(tt, tt);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.mul(b, b);
            }
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        let r_alt = self.p - r;
        Some(r.min(r_alt))
    }

    pub fn poly_eval(&mut self, poly: &[u64], x: u64) -> u64 {
        if poly.is_empty() {
            return 0;
        }
        let mut it = poly.iter().rev();
        let mut acc = *it.next().unwrap_or(&0);
        for &c in it {
            acc = self.mul(acc, x);
            acc = self.add(acc, c);
        }
        acc
    }

    pub fn poly_add(&mut self, a: &[u64], b: &[u64]) -> Vec<u64> {
        let n = a.len().max(b.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let av = a.get(i).copied().unwrap_or(0);
            let bv = b.get(i).copied().unwrap_or(0);
            *slot = if i < a.len() && i < b.len() {
                self.add(av, bv)
            } else {
                av + bv
            };
        }
        trim_poly(&mut out);
        out
    }

    pub fn poly_sub(&mut self, a: &[u64], b: &[u64]) -> Vec<u64> {
        let n = a.len().max(b.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let av = a.get(i).copied().unwrap_or(0);
            let bv = b.get(i).copied().unwrap_or(0);
            *slot = if i < b.len() {
                self.sub(av, bv)
            } else {
                av
            };
        }
        trim_poly(&mut out);
        out
    }

    pub fn poly_mul_schoolbook(&mut self, a: &[u64], b: &[u64]) -> Vec<u64> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let mut out = vec![0u64; a.len() + b.len() - 1];
        let mut touched = vec![false; out.len()];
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
                    self.mul(ai, bj)
                };
                if touched[i + j] {
                    out[i + j] = self.add(out[i + j], prod);
                } else {
                    out[i + j] = prod;
                    touched[i + j] = true;
                }
            }
        }
        trim_poly(&mut out);
        out
    }

    /// Karatsuba polynomial multiplication with small-degree schoolbook threshold.
    pub fn poly_mul(&mut self, a: &[u64], b: &[u64]) -> Vec<u64> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        if a.len().min(b.len()) <= 6 {
            return self.poly_mul_schoolbook(a, b);
        }
        let m = a.len().max(b.len()) / 2;
        let (a0, a1) = split_at_clamped(a, m);
        let (b0, b1) = split_at_clamped(b, m);
        let z0 = self.poly_mul(a0, b0);
        let z2 = self.poly_mul(a1, b1);
        let sa = self.poly_add(a0, a1);
        let sb = self.poly_add(b0, b1);
        let z1_full = self.poly_mul(&sa, &sb);
        let z1_tmp = self.poly_sub(&z1_full, &z0);
        let z1 = self.poly_sub(&z1_tmp, &z2);

        let mut out = vec![0u64; a.len() + b.len() - 1];
        for (i, &v) in z0.iter().enumerate() {
            if i < out.len() {
                out[i] = v;
            }
        }
        for (i, &v) in z1.iter().enumerate() {
            if v != 0 && i + m < out.len() {
                out[i + m] = if out[i + m] == 0 {
                    v
                } else {
                    self.add(out[i + m], v)
                };
            }
        }
        for (i, &v) in z2.iter().enumerate() {
            if v != 0 && i + 2 * m < out.len() {
                out[i + 2 * m] = if out[i + 2 * m] == 0 {
                    v
                } else {
                    self.add(out[i + 2 * m], v)
                };
            }
        }
        trim_poly(&mut out);
        out
    }

    /// Remainder of `num` modulo a MONIC polynomial `den` (`den.last() == Some(&1)`).
    pub fn poly_rem_monic(&mut self, num: &[u64], den: &[u64]) -> Vec<u64> {
        assert!(!den.is_empty() && den.last() == Some(&1));
        let d = den.len() - 1;
        if num.len() <= d {
            let mut r = num.to_vec();
            trim_poly(&mut r);
            return r;
        }
        if d == 0 {
            return Vec::new();
        }
        let mut r = num.to_vec();
        for pos in (d..r.len()).rev() {
            let lead = r[pos];
            r[pos] = 0;
            if lead == 0 {
                continue;
            }
            let shift = pos - d;
            for j in 0..d {
                let c = den[j];
                if c != 0 {
                    let prod = if c == 1 { lead } else { self.mul(lead, c) };
                    r[shift + j] = self.sub(r[shift + j], prod);
                }
            }
        }
        trim_poly(&mut r);
        r
    }

    /// Monic Euclidean GCD over F_p.
    pub fn poly_gcd_monic(&mut self, a: &[u64], b: &[u64]) -> Vec<u64> {
        let mut u = a.to_vec();
        let mut v = b.to_vec();
        trim_poly(&mut u);
        trim_poly(&mut v);
        if u.is_empty() {
            return self.make_monic(&v);
        }
        u = self.make_monic(&u);
        while !v.is_empty() {
            let vm = self.make_monic(&v);
            let r = self.poly_rem_monic(&u, &vm);
            u = vm;
            v = r;
        }
        u
    }

    pub fn make_monic(&mut self, poly: &[u64]) -> Vec<u64> {
        let mut p = poly.to_vec();
        trim_poly(&mut p);
        let Some(&lc) = p.last() else {
            return p;
        };
        if lc == 1 {
            return p;
        }
        let inv_lc = self.inv(lc);
        for c in &mut p {
            if *c != 0 {
                *c = self.mul(*c, inv_lc);
            }
        }
        p
    }

    /// Power-series reciprocal `U(x)^{-1} mod x^n` for `U(0) == 1` via Newton iteration
    /// (`G_{2k} = G_k (2 - U G_k) mod x^{2k}`, zero field inversions required).
    pub fn newton_recip_mod_xn(&mut self, u: &[u64], n: usize) -> Vec<u64> {
        if n == 0 {
            return Vec::new();
        }
        assert_eq!(u.first().copied().unwrap_or(0), 1, "newton_recip requires U(0) == 1");
        let mut g = vec![1u64];
        let mut k = 1usize;
        while k < n {
            let next_k = (2 * k).min(n);
            let u_trunc = &u[..u.len().min(next_k)];
            let mut ug = self.poly_mul(u_trunc, &g);
            ug.truncate(next_k);
            // Compute H = (2 - U * G) mod x^{next_k}. Since U*G == 1 mod x^k,
            // H_0 = 1, H_{1..k} = 0, and H_{k..next_k} = -ug_{k..next_k}.
            let mut neg_tail = Vec::with_capacity(next_k - k);
            for i in k..next_k {
                let v = ug.get(i).copied().unwrap_or(0);
                neg_tail.push(self.neg(v));
            }
            let corr = self.poly_mul(&g, &neg_tail);
            g.resize(next_k, 0);
            for i in 0..(next_k - k) {
                g[k + i] = corr.get(i).copied().unwrap_or(0);
            }
            k = next_k;
        }
        g.truncate(n);
        g
    }

    /// Bostan-Lecerf-Schost transposed middle-product + Karatsuba subproduct-tree
    /// multipoint evaluation of `poly` (degree <= n, monic allowed) at `pts` (`pts.len() == n`).
    pub fn fast_multipoint_eval(&mut self, poly: &[u64], pts: &[u64]) -> Vec<u64> {
        let n = pts.len();
        if n == 0 {
            return Vec::new();
        }
        if n == 1 {
            return vec![self.poly_eval(poly, pts[0])];
        }
        let tree = SubproductNode::build(self, pts);
        // Reduce `poly` modulo the degree-n monic root polynomial `tree.poly` so deg(rem) < n.
        let rem = if poly.len() < n + 1 {
            poly.to_vec()
        } else if poly.len() == n + 1 && poly.last() == Some(&1) {
            // Both `poly` and `tree.poly` are monic of exact degree n: remainder is `poly - tree.poly`.
            self.poly_sub(poly, &tree.poly)
        } else {
            self.poly_rem_monic(poly, &tree.poly)
        };
        if rem.is_empty() {
            return vec![0u64; n];
        }
        // rev_n(M) has constant term 1 because M is monic of degree n.
        let mut rev_m = vec![0u64; n + 1];
        for (i, &c) in tree.poly.iter().enumerate() {
            rev_m[n - i] = c;
        }
        let q = self.newton_recip_mod_xn(&rev_m, n);
        // rev_{n-1}(rem): coefficient of x^i is rem[n - 1 - i].
        let mut rev_rem = vec![0u64; n];
        for (i, slot) in rev_rem.iter_mut().enumerate() {
            *slot = rem.get(n - 1 - i).copied().unwrap_or(0);
        }
        let prod = self.poly_mul(&q, &rev_rem);
        let mut v_root = vec![0u64; n];
        for (r, slot) in v_root.iter_mut().enumerate() {
            *slot = prod.get(n - 1 - r).copied().unwrap_or(0);
        }
        let mut out = Vec::with_capacity(n);
        tree.eval_down(self, &v_root, &mut out);
        out
    }
}

struct SubproductNode {
    deg: usize,
    poly: Vec<u64>,
    children: Option<(Box<SubproductNode>, Box<SubproductNode>)>,
}

impl SubproductNode {
    fn build(cf: &mut CounterField, pts: &[u64]) -> Self {
        let n = pts.len();
        debug_assert!(n >= 1);
        if n == 1 {
            let neg_z = cf.neg(pts[0]);
            return Self {
                deg: 1,
                poly: vec![neg_z, 1],
                children: None,
            };
        }
        let mid = n / 2;
        let left = Self::build(cf, &pts[..mid]);
        let right = Self::build(cf, &pts[mid..]);
        let poly = cf.poly_mul(&left.poly, &right.poly);
        Self {
            deg: n,
            poly,
            children: Some((Box::new(left), Box::new(right))),
        }
    }

    fn eval_down(&self, cf: &mut CounterField, v: &[u64], out: &mut Vec<u64>) {
        debug_assert_eq!(v.len(), self.deg);
        let Some((left, right)) = &self.children else {
            out.push(v[0]);
            return;
        };
        let ml = left.deg;
        let mr = right.deg;
        // (V_L)_i = [x^{mr + i}](M_R(x) * V(x)) for 0 <= i < ml.
        let prod_l = cf.poly_mul(&right.poly, v);
        let mut vl = vec![0u64; ml];
        for (i, slot) in vl.iter_mut().enumerate() {
            *slot = prod_l.get(mr + i).copied().unwrap_or(0);
        }
        // (V_R)_i = [x^{ml + i}](M_L(x) * V(x)) for 0 <= i < mr.
        let prod_r = cf.poly_mul(&left.poly, v);
        let mut vr = vec![0u64; mr];
        for (i, slot) in vr.iter_mut().enumerate() {
            *slot = prod_r.get(ml + i).copied().unwrap_or(0);
        }
        left.eval_down(cf, &vl, out);
        right.eval_down(cf, &vr, out);
    }
}

fn split_at_clamped(a: &[u64], mid: usize) -> (&[u64], &[u64]) {
    if a.len() <= mid {
        (a, &[])
    } else {
        a.split_at(mid)
    }
}

pub fn trim_poly(p: &mut Vec<u64>) {
    while p.last() == Some(&0) {
        p.pop();
    }
}

// --- Uncharged exact F_p helpers for curve setup and rank census ---

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

pub fn fp_pow(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut out = 1u64;
    while e > 0 {
        if e & 1 == 1 {
            out = fp_mul(out, a, p);
        }
        e >>= 1;
        if e > 0 {
            a = fp_mul(a, a, p);
        }
    }
    out
}

pub fn fp_inv(a: u64, p: u64) -> u64 {
    assert_ne!(a, 0, "fp_inv(0)");
    fp_pow(a, p - 2, p)
}

/// Exact Gaussian-elimination RREF rank over F_p.
pub fn rref_rank(rows: &[Vec<u64>], ncols: usize, p: u64) -> usize {
    let mut mat: Vec<Vec<u64>> = rows.iter().map(|r| {
        let mut v = vec![0u64; ncols];
        for (i, &x) in r.iter().take(ncols).enumerate() {
            v[i] = x % p;
        }
        v
    }).collect();
    let nrows = mat.len();
    let mut rank = 0usize;
    for col in 0..ncols {
        let Some(piv) = (rank..nrows).find(|&r| mat[r][col] != 0) else {
            continue;
        };
        mat.swap(rank, piv);
        let inv_p = fp_inv(mat[rank][col], p);
        for cell in mat[rank].iter_mut().take(ncols).skip(col) {
            *cell = fp_mul(*cell, inv_p, p);
        }
        let piv_row = mat[rank].clone();
        for (r, row) in mat.iter_mut().enumerate() {
            if r != rank && row[col] != 0 {
                let factor = row[col];
                for c in col..ncols {
                    let sub = fp_mul(factor, piv_row[c], p);
                    row[c] = fp_sub(row[c], sub, p);
                }
            }
        }
        rank += 1;
        if rank == nrows {
            break;
        }
    }
    rank
}

pub fn det3x3(m: &[[u64; 3]; 3], p: u64) -> u64 {
    let t0 = fp_mul(
        m[0][0],
        fp_sub(fp_mul(m[1][1], m[2][2], p), fp_mul(m[1][2], m[2][1], p), p),
        p,
    );
    let t1 = fp_mul(
        m[0][1],
        fp_sub(fp_mul(m[1][0], m[2][2], p), fp_mul(m[1][2], m[2][0], p), p),
        p,
    );
    let t2 = fp_mul(
        m[0][2],
        fp_sub(fp_mul(m[1][0], m[2][1], p), fp_mul(m[1][1], m[2][0], p), p),
        p,
    );
    fp_add(fp_sub(t0, t1, p), t2, p)
}
