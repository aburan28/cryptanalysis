//! High-degree Riemann-Roch osculating / Padé section splitting (`L(d*O)` for
//! `d in {4, 5, 6, 8, 10}`, zero Semaev summation polynomials) with `O(d^3)` lockstep
//! batched `F_p` Gaussian elimination and `O(deg(g)^2 log |B|)` subproduct-tree
//! polynomial remainder / batch-GCD factor-base splitting.

use std::time::Instant;

use crate::ec::{
    batch_inv_fp, fp_inv_c, fp_mul_c, fp_sqr_c, mod_add, mod_mul, mod_neg, mod_pow, mod_sub,
    peak_rss_kb, Barrett64, Curve, OpCounters, Point, SplitMix64, VolcanoCurve,
};
use crate::ic_m5::{IcSolveResult, Relation, SparseEchelon};

pub const RR_BATCH: usize = 32;

/// Stack-allocated small polynomial of degree `<= 11` over `F_p` (zero heap allocations).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SmallPoly {
    pub c: [u64; 12],
    pub len: usize,
}

impl SmallPoly {
    #[inline]
    pub const fn zero() -> Self {
        Self { c: [0; 12], len: 0 }
    }

    #[inline]
    pub const fn one() -> Self {
        let mut c = [0u64; 12];
        c[0] = 1;
        Self { c, len: 1 }
    }

    pub fn from_slice(s: &[u64]) -> Self {
        assert!(s.len() <= 12);
        let mut out = Self {
            c: [0; 12],
            len: s.len(),
        };
        out.c[..s.len()].copy_from_slice(s);
        out.trim();
        out
    }

    #[inline]
    pub fn trim(&mut self) {
        while self.len > 0 && self.c[self.len - 1] == 0 {
            self.len -= 1;
        }
    }

    #[inline]
    pub const fn is_zero(&self) -> bool {
        self.len == 0
    }

    #[inline]
    pub const fn degree(&self) -> usize {
        self.len.saturating_sub(1)
    }

    #[inline]
    pub fn eval_horner(&self, x: u64, p: u64, cnt: &mut OpCounters) -> u64 {
        let mut acc = 0u64;
        for i in (0..self.len).rev() {
            acc = mod_add(fp_mul_c(acc, x, p, cnt), self.c[i], p);
        }
        acc
    }

    #[inline]
    pub fn sqr(&self, p: u64, cnt: &mut OpCounters) -> Self {
        if self.len == 0 {
            return Self::zero();
        }
        let mut out = Self {
            c: [0; 12],
            len: 2 * self.len - 1,
        };
        for i in 0..self.len {
            let ai = self.c[i];
            if ai == 0 {
                continue;
            }
            let sq = if ai == 1 { 1 } else { fp_sqr_c(ai, p, cnt) };
            out.c[2 * i] = mod_add(out.c[2 * i], sq, p);
            for j in (i + 1)..self.len {
                let aj = self.c[j];
                if aj != 0 {
                    let prod = fp_mul_c(ai, aj, p, cnt);
                    out.c[i + j] = mod_add(out.c[i + j], mod_add(prod, prod, p), p);
                }
            }
        }
        out.trim();
        out
    }

    /// Compute `self^2 - (x^3 + a*x + b) * v^2` on the stack.
    #[inline]
    pub fn norm_weierstrass(&self, v: &Self, a: u64, b: u64, p: u64, cnt: &mut OpCounters) -> Self {
        let u2 = self.sqr(p, cnt);
        let v2 = v.sqr(p, cnt);
        let mut out = Self {
            c: [0; 12],
            len: u2.len.max(if v2.len == 0 { 0 } else { v2.len + 3 }),
        };
        out.c[..u2.len].copy_from_slice(&u2.c[..u2.len]);
        for i in 0..v2.len {
            let vi = v2.c[i];
            if vi == 0 {
                continue;
            }
            let b_vi = if b == 1 {
                vi
            } else if vi == 1 {
                b
            } else {
                fp_mul_c(b, vi, p, cnt)
            };
            let a_vi = if a == 1 {
                vi
            } else if vi == 1 {
                a
            } else {
                fp_mul_c(a, vi, p, cnt)
            };
            out.c[i] = mod_sub(out.c[i], b_vi, p);
            out.c[i + 1] = mod_sub(out.c[i + 1], a_vi, p);
            out.c[i + 3] = mod_sub(out.c[i + 3], vi, p);
        }
        out.trim();
        out
    }

    /// Synthetic division by `(X - root)` in place; returns remainder `self(root)`.
    #[inline]
    pub fn div_by_linear_in_place(&mut self, root: u64, p: u64, cnt: &mut OpCounters) -> u64 {
        if self.len == 0 {
            return 0;
        }
        let mut carry = self.c[self.len - 1];
        for i in (0..(self.len - 1)).rev() {
            let cur = self.c[i];
            self.c[i] = carry;
            let prod = if carry == 1 {
                root
            } else if root == 0 {
                0
            } else {
                fp_mul_c(carry, root, p, cnt)
            };
            carry = mod_add(cur, prod, p);
        }
        self.c[self.len - 1] = 0;
        self.len -= 1;
        self.trim();
        carry
    }

    #[inline]
    pub fn make_monic_with_inv(mut self, inv_lc: u64, p: u64, cnt: &mut OpCounters) -> Self {
        if self.len == 0 {
            return self;
        }
        if self.c[self.len - 1] == 1 {
            return self;
        }
        for i in 0..(self.len - 1) {
            if self.c[i] != 0 {
                self.c[i] = fp_mul_c(self.c[i], inv_lc, p, cnt);
            }
        }
        self.c[self.len - 1] = 1;
        self
    }

    #[inline]
    pub fn make_monic(self, p: u64, cnt: &mut OpCounters) -> Self {
        if self.len == 0 {
            return self;
        }
        let lc = self.c[self.len - 1];
        if lc == 1 {
            return self;
        }
        let inv = fp_inv_c(lc, p, cnt);
        self.make_monic_with_inv(inv, p, cnt)
    }

    #[inline]
    pub fn div_rem_monic(&self, rhs: &Self, p: u64, cnt: &mut OpCounters) -> (Self, Self) {
        debug_assert!(!rhs.is_zero() && rhs.c[rhs.len - 1] == 1);
        if self.len < rhs.len {
            return (Self::zero(), *self);
        }
        if rhs.len == 1 {
            return (*self, Self::zero());
        }
        let d = rhs.len - 1;
        let mut rem = *self;
        let q_len = self.len - d;
        let mut quot = Self {
            c: [0; 12],
            len: q_len,
        };
        for shift in (0..q_len).rev() {
            let lead = rem.c[shift + d];
            rem.c[shift + d] = 0;
            if lead != 0 {
                quot.c[shift] = lead;
                for i in 0..d {
                    let rc = rhs.c[i];
                    if rc != 0 {
                        let sub_v = if lead == 1 {
                            rc
                        } else if rc == 1 {
                            lead
                        } else {
                            fp_mul_c(lead, rc, p, cnt)
                        };
                        rem.c[shift + i] = mod_sub(rem.c[shift + i], sub_v, p);
                    }
                }
            }
        }
        rem.len = d;
        rem.trim();
        quot.trim();
        (quot, rem)
    }

    #[inline]
    pub fn rem_monic(&self, rhs: &Self, p: u64, cnt: &mut OpCounters) -> Self {
        self.div_rem_monic(rhs, p, cnt).1
    }

    #[inline]
    pub fn gcd_monic(a: &Self, b: &Self, p: u64, cnt: &mut OpCounters) -> Self {
        if a.is_zero() {
            return b.make_monic(p, cnt);
        }
        if b.is_zero() {
            return a.make_monic(p, cnt);
        }
        let mut u = a.make_monic(p, cnt);
        let mut v = b.make_monic(p, cnt);
        while !v.is_zero() {
            let r = u.rem_monic(&v, p, cnt);
            u = v;
            v = r.make_monic(p, cnt);
        }
        u
    }

    #[inline]
    pub fn has_common_root_with(&self, other: &Self, p: u64, cnt: &mut OpCounters) -> bool {
        if self.len <= 1 || other.len <= 1 {
            return false;
        }
        Self::gcd_monic(self, other, p, cnt).degree() > 0
    }
}

/// General-degree univariate polynomial over `F_p` for subproduct trees.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp {
    pub coeffs: Vec<u64>,
}

impl PolyFp {
    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn from_coeffs(mut coeffs: Vec<u64>) -> Self {
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    pub fn from_small(sp: &SmallPoly) -> Self {
        Self {
            coeffs: sp.c[..sp.len].to_vec(),
        }
    }

    pub fn to_small(&self) -> SmallPoly {
        SmallPoly::from_slice(&self.coeffs)
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    #[inline]
    pub fn degree(&self) -> usize {
        self.coeffs.len().saturating_sub(1)
    }

    pub fn sub(&self, rhs: &Self, p: u64) -> Self {
        let n = self.coeffs.len().max(rhs.coeffs.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = rhs.coeffs.get(i).copied().unwrap_or(0);
            out.push(mod_sub(a, b, p));
        }
        Self::from_coeffs(out)
    }

    /// Lazy-accumulated `u128` Cauchy convolution over `F_p` (`p < 2^22`, so `<= 2^20` terms
    /// accumulate without overflow before a single `% p` per output coefficient).
    pub fn mul(&self, rhs: &Self, p: u64, c: &mut OpCounters) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let na = self.coeffs.len();
        let nb = rhs.coeffs.len();
        let out_len = na + nb - 1;
        let mut out = vec![0u64; out_len];
        let p128 = p as u128;
        let mut muls = 0u64;
        for (k, out_k) in out.iter_mut().enumerate() {
            let i_min = k.saturating_sub(nb - 1);
            let i_max = k.min(na - 1);
            let mut sum: u128 = 0;
            for i in i_min..=i_max {
                sum += (self.coeffs[i] as u128) * (rhs.coeffs[k - i] as u128);
            }
            muls += (i_max - i_min + 1) as u64;
            *out_k = (sum % p128) as u64;
        }
        c.fp_mul += muls;
        Self::from_coeffs(out)
    }

    /// Fast remainder `self mod rhs` for monic `rhs`.
    pub fn rem_monic(&self, rhs: &Self, p: u64, c: &mut OpCounters) -> Self {
        if self.coeffs.len() < rhs.coeffs.len() {
            return self.clone();
        }
        if self.coeffs.len() == rhs.coeffs.len()
            && self.coeffs.last() == Some(&1)
            && rhs.coeffs.last() == Some(&1)
        {
            return self.sub(rhs, p);
        }
        let d = rhs.degree();
        if d == 0 {
            return Self::zero();
        }
        let bm = Barrett64::new(p);
        // Fast scalar-register specializations for degree 1 and degree 2!
        if d == 1 {
            let root = mod_neg(rhs.coeffs[0], p);
            let mut acc = *self.coeffs.last().unwrap();
            for &cf in self.coeffs[..self.coeffs.len() - 1].iter().rev() {
                c.fp_mul += 1;
                acc = mod_add(bm.mul(acc, root), cf, p);
            }
            return if acc == 0 {
                Self::zero()
            } else {
                Self { coeffs: vec![acc] }
            };
        }
        if d == 2 {
            let neg_g0 = mod_neg(rhs.coeffs[0], p);
            let neg_g1 = mod_neg(rhs.coeffs[1], p);
            let n = self.coeffs.len();
            let mut a1 = self.coeffs[n - 1];
            let mut a0 = self.coeffs[n - 2];
            for &cf in self.coeffs[..n - 2].iter().rev() {
                c.fp_mul += 2;
                let next_a1 = mod_add(bm.mul(a1, neg_g1), a0, p);
                let next_a0 = mod_add(bm.mul(a1, neg_g0), cf, p);
                a1 = next_a1;
                a0 = next_a0;
            }
            return Self::from_coeffs(vec![a0, a1]);
        }

        let mut rem = self.coeffs.clone();
        let q_len = rem.len() - d;
        for shift in (0..q_len).rev() {
            let lead = rem[shift + d];
            rem[shift + d] = 0;
            if lead != 0 {
                for i in 0..d {
                    let rc = rhs.coeffs[i];
                    if rc != 0 {
                        let sub_v = if lead == 1 {
                            rc
                        } else if rc == 1 {
                            lead
                        } else {
                            c.fp_mul += 1;
                            bm.mul(lead, rc)
                        };
                        rem[shift + i] = mod_sub(rem[shift + i], sub_v, p);
                    }
                }
            }
        }
        rem.truncate(d);
        Self::from_coeffs(rem)
    }

    /// Remainder `self mod rhs` where `rhs` is a monic `SmallPoly` (`1 <= deg <= 11`), zero heap allocs!
    pub fn rem_monic_small(&self, rhs: &SmallPoly, p: u64, c: &mut OpCounters) -> SmallPoly {
        let d = rhs.degree();
        if self.coeffs.len() < rhs.len {
            return SmallPoly::from_slice(&self.coeffs);
        }
        if d == 0 {
            return SmallPoly::zero();
        }
        let bm = Barrett64::new(p);
        if d == 1 {
            let root = mod_neg(rhs.c[0], p);
            let mut acc = *self.coeffs.last().unwrap();
            for &cf in self.coeffs[..self.coeffs.len() - 1].iter().rev() {
                c.fp_mul += 1;
                acc = mod_add(bm.mul(acc, root), cf, p);
            }
            return if acc == 0 {
                SmallPoly::zero()
            } else {
                SmallPoly::from_slice(&[acc])
            };
        }
        if d == 2 {
            let neg_g0 = mod_neg(rhs.c[0], p);
            let neg_g1 = mod_neg(rhs.c[1], p);
            let n = self.coeffs.len();
            let mut a1 = self.coeffs[n - 1];
            let mut a0 = self.coeffs[n - 2];
            for &cf in self.coeffs[..n - 2].iter().rev() {
                c.fp_mul += 2;
                let next_a1 = mod_add(bm.mul(a1, neg_g1), a0, p);
                let next_a0 = mod_add(bm.mul(a1, neg_g0), cf, p);
                a1 = next_a1;
                a0 = next_a0;
            }
            return SmallPoly::from_slice(&[a0, a1]);
        }

        // Sliding window of width `d <= 11` on stack — ZERO heap clone of `self.coeffs`!
        let n = self.coeffs.len();
        let mut win = [0u64; 12];
        for (j, slot) in win.iter_mut().take(d).enumerate() {
            *slot = self.coeffs[n - d + j];
        }
        for idx in (0..(n - d)).rev() {
            let lead = win[d - 1];
            for j in (1..d).rev() {
                win[j] = win[j - 1];
            }
            win[0] = self.coeffs[idx];
            if lead != 0 {
                for (wj, &rc) in win.iter_mut().zip(rhs.c.iter()).take(d) {
                    if rc != 0 {
                        c.fp_mul += 1;
                        *wj = mod_sub(*wj, bm.mul(lead, rc), p);
                    }
                }
            }
        }
        SmallPoly::from_slice(&win[..d])
    }
}

struct FbNode {
    poly: PolyFp,
    left: Option<usize>,
    right: Option<usize>,
    leaf_idx: Option<usize>,
}

struct ProdNode {
    poly: PolyFp,
    left: Option<usize>,
    right: Option<usize>,
    cand_idx: Option<usize>,
}

/// Binary subproduct tree over factor-base `x`-coordinates `X(B)` supporting
/// `O(deg(g)^2 log |B|)` amortized batch-GCD smoothness testing and root extraction.
pub struct SubproductSplitter {
    xs: Vec<u64>,
    nodes: Vec<FbNode>,
    root: usize,
}

impl SubproductSplitter {
    pub fn build(xs: Vec<u64>, p: u64, c: &mut OpCounters) -> Self {
        assert!(!xs.is_empty());
        let mut nodes = Vec::with_capacity(2 * xs.len());
        let root = Self::build_rec(&xs, 0, xs.len(), p, &mut nodes, c);
        Self { xs, nodes, root }
    }

    fn build_rec(
        xs: &[u64],
        lo: usize,
        hi: usize,
        p: u64,
        nodes: &mut Vec<FbNode>,
        c: &mut OpCounters,
    ) -> usize {
        if hi - lo == 1 {
            let id = nodes.len();
            nodes.push(FbNode {
                poly: PolyFp {
                    coeffs: vec![mod_neg(xs[lo], p), 1],
                },
                left: None,
                right: None,
                leaf_idx: Some(lo),
            });
            return id;
        }
        let mid = lo + (hi - lo) / 2;
        let left = Self::build_rec(xs, lo, mid, p, nodes, c);
        let right = Self::build_rec(xs, mid, hi, p, nodes, c);
        let poly = nodes[left].poly.mul(&nodes[right].poly, p, c);
        let id = nodes.len();
        nodes.push(FbNode {
            poly,
            left: Some(left),
            right: Some(right),
            leaf_idx: None,
        });
        id
    }

    pub fn byte_size(&self) -> usize {
        let coeff_words: usize = self.nodes.iter().map(|n| n.poly.coeffs.len()).sum();
        coeff_words * std::mem::size_of::<u64>() + self.xs.len() * std::mem::size_of::<u64>()
    }

    fn build_prod_rec(
        cands: &[SmallPoly],
        lo: usize,
        hi: usize,
        p: u64,
        tree: &mut Vec<ProdNode>,
        c: &mut OpCounters,
    ) -> usize {
        if hi - lo == 1 {
            let id = tree.len();
            tree.push(ProdNode {
                poly: PolyFp::from_small(&cands[lo]),
                left: None,
                right: None,
                cand_idx: Some(lo),
            });
            return id;
        }
        let mid = lo + (hi - lo) / 2;
        let left = Self::build_prod_rec(cands, lo, mid, p, tree, c);
        let right = Self::build_prod_rec(cands, mid, hi, p, tree, c);
        let poly = tree[left].poly.mul(&tree[right].poly, p, c);
        let id = tree.len();
        tree.push(ProdNode {
            poly,
            left: Some(left),
            right: Some(right),
            cand_idx: None,
        });
        id
    }

    fn descend_rem_rec(
        node_id: usize,
        parent_rem: &PolyFp,
        tree: &[ProdNode],
        out_rems: &mut [SmallPoly],
        p: u64,
        c: &mut OpCounters,
    ) {
        let node = &tree[node_id];
        if let Some(j) = node.cand_idx {
            let sp = node.poly.to_small();
            out_rems[j] = parent_rem.rem_monic_small(&sp, p, c);
            return;
        }
        let my_rem = parent_rem.rem_monic(&node.poly, p, c);
        if let Some(l) = node.left {
            Self::descend_rem_rec(l, &my_rem, tree, out_rems, p, c);
        }
        if let Some(r) = node.right {
            Self::descend_rem_rec(r, &my_rem, tree, out_rems, p, c);
        }
    }

    fn extract_roots_rec(
        &self,
        node_id: usize,
        cur_h: &SmallPoly,
        out_indices: &mut Vec<usize>,
        p: u64,
        c: &mut OpCounters,
    ) {
        if cur_h.degree() == 0 {
            return;
        }
        let node = &self.nodes[node_id];
        if let Some(idx) = node.leaf_idx {
            out_indices.push(idx);
            return;
        }
        let left_id = node.left.unwrap();
        let right_id = node.right.unwrap();
        let rem_l = self.nodes[left_id].poly.rem_monic_small(cur_h, p, c);
        let h_left = SmallPoly::gcd_monic(cur_h, &rem_l, p, c);
        let h_right = if h_left.degree() == 0 {
            *cur_h
        } else if h_left.degree() == cur_h.degree() {
            SmallPoly::one()
        } else {
            cur_h.div_rem_monic(&h_left, p, c).0
        };
        if h_left.degree() > 0 {
            self.extract_roots_rec(left_id, &h_left, out_indices, p, c);
        }
        if h_right.degree() > 0 {
            self.extract_roots_rec(right_id, &h_right, out_indices, p, c);
        }
    }

    /// Test a batch of monic candidate `SmallPoly`s `g_j(X)` for complete splitting in `X(B)`
    /// via upward product tree + downward remainder tree + stack `gcd(g_j, r_j)`.
    pub fn split_batch(
        &self,
        cands: &[SmallPoly],
        p: u64,
        c: &mut OpCounters,
    ) -> Vec<Option<Vec<(usize, u32)>>> {
        let m = cands.len();
        if m == 0 {
            return Vec::new();
        }
        let fb_root_poly = &self.nodes[self.root].poly;
        let avg_deg = cands[0].degree().max(1);
        let mut rems = vec![SmallPoly::zero(); m];

        // Use product/remainder tree whenever batch total degree is comparable to `|B|`,
        // and zero-allocation sliding-window `rem_monic_small` when `|B| >> m * deg`.
        if fb_root_poly.degree() <= 2 * m * avg_deg {
            let mut prod_tree = Vec::with_capacity(2 * m);
            let prod_root = Self::build_prod_rec(cands, 0, m, p, &mut prod_tree, c);
            Self::descend_rem_rec(prod_root, fb_root_poly, &prod_tree, &mut rems, p, c);
        } else {
            for (j, g) in cands.iter().enumerate() {
                rems[j] = fb_root_poly.rem_monic_small(g, p, c);
            }
        }

        let mut results = Vec::with_capacity(m);
        for (j, g) in cands.iter().enumerate() {
            let deg_g = g.degree();
            if deg_g == 0 {
                results.push(None);
                continue;
            }
            let r = &rems[j];
            let radical = if r.is_zero() {
                *g
            } else if deg_g == 1 {
                results.push(None);
                continue;
            } else {
                let h = SmallPoly::gcd_monic(g, r, p, c);
                if h.degree() == 0 {
                    results.push(None);
                    continue;
                }
                let mut q = g.div_rem_monic(&h, p, c).0;
                let mut ok = true;
                while q.degree() > 0 {
                    let rq = h.rem_monic(&q, p, c);
                    let g2 = SmallPoly::gcd_monic(&q, &rq, p, c);
                    if g2.degree() == 0 {
                        ok = false;
                        break;
                    }
                    q = q.div_rem_monic(&g2, p, c).0;
                }
                if !ok {
                    results.push(None);
                    continue;
                }
                h
            };

            let mut root_indices = Vec::with_capacity(deg_g);
            self.extract_roots_rec(self.root, &radical, &mut root_indices, p, c);
            root_indices.sort_unstable();

            let mut mults = Vec::with_capacity(root_indices.len());
            let mut cur_q = *g;
            let mut total_mult = 0usize;
            for idx in root_indices {
                let root_val = self.xs[idx];
                let mut mu = 0u32;
                while cur_q.degree() > 0 {
                    let mut tmp = cur_q;
                    let rem = tmp.div_by_linear_in_place(root_val, p, c);
                    if rem == 0 {
                        mu += 1;
                        total_mult += 1;
                        cur_q = tmp;
                    } else {
                        break;
                    }
                }
                if mu > 0 {
                    mults.push((idx, mu));
                }
            }
            if total_mult == deg_g {
                results.push(Some(mults));
            } else {
                results.push(None);
            }
        }
        results
    }
}

/// Probe contact specification for an RR osculating / Padé arm in `L(d*O)`.
#[derive(Clone, Debug)]
pub struct RrPadeSpec {
    pub name: &'static str,
    pub d: usize,
    pub probe_mults: &'static [usize],
}

impl RrPadeSpec {
    pub fn total_contact(&self) -> usize {
        self.probe_mults.iter().sum()
    }

    pub fn residual_deg(&self) -> usize {
        self.d - self.total_contact()
    }
}

pub const SPEC_D4_M1: RrPadeSpec = RrPadeSpec {
    name: "rr_pade_d4_m1",
    d: 4,
    probe_mults: &[1, 1, 1],
};
pub const SPEC_D4_M2: RrPadeSpec = RrPadeSpec {
    name: "rr_pade_d4_m2",
    d: 4,
    probe_mults: &[2, 1],
};
pub const SPEC_D5_M1: RrPadeSpec = RrPadeSpec {
    name: "rr_pade_d5_m1",
    d: 5,
    probe_mults: &[1, 1, 1, 1],
};
pub const SPEC_D5_M2: RrPadeSpec = RrPadeSpec {
    name: "rr_pade_d5_m2",
    d: 5,
    probe_mults: &[2, 2],
};
pub const SPEC_D6_M1: RrPadeSpec = RrPadeSpec {
    name: "rr_pade_d6_m1",
    d: 6,
    probe_mults: &[1, 1, 1, 1, 1],
};
pub const SPEC_D6_M2: RrPadeSpec = RrPadeSpec {
    name: "rr_pade_d6_m2",
    d: 6,
    probe_mults: &[2, 2, 1],
};
pub const SPEC_D8_M1: RrPadeSpec = RrPadeSpec {
    name: "rr_pade_d8_m1",
    d: 8,
    probe_mults: &[1, 1, 1, 1, 1, 1, 1],
};
pub const SPEC_D8_M2: RrPadeSpec = RrPadeSpec {
    name: "rr_pade_d8_m2",
    d: 8,
    probe_mults: &[2, 2, 2, 1],
};
pub const SPEC_D4_DEG2_M1: RrPadeSpec = RrPadeSpec {
    name: "rr_pade_d4_deg2_m1",
    d: 4,
    probe_mults: &[1, 1],
};
pub const SPEC_D4_DEG2_M2: RrPadeSpec = RrPadeSpec {
    name: "rr_pade_d4_deg2_m2",
    d: 4,
    probe_mults: &[2],
};

#[derive(Clone, Copy, Debug)]
pub struct BuiltSection {
    pub u: SmallPoly,
    pub v: SmallPoly,
    pub g_monic: SmallPoly,
    pub probe_a: u64,
    pub probe_b: u64,
}

/// Fill `m` Hensel-Taylor vanishing rows in `mat[row_off .. row_off + m]` for `L(d*O)`
/// at probe `R = (x0, y0)` given pre-inverted `inv_2y0 = (2*y0)^{-1} mod p`.
#[allow(clippy::too_many_arguments)]
pub fn fill_osculating_rows(
    d: usize,
    x0: u64,
    y0: u64,
    inv_2y0: u64,
    m: usize,
    curve_a: u64,
    p: u64,
    mat: &mut [[u64; 10]; 10],
    row_off: usize,
    c: &mut OpCounters,
) {
    debug_assert!(d <= 10 && row_off + m <= 10);
    let mut y_ser = [0u64; 10];
    y_ser[0] = y0;
    if m >= 2 {
        let x0_2 = fp_sqr_c(x0, p, c);
        let three_x0_2 = mod_add(mod_add(x0_2, x0_2, p), x0_2, p);
        let w1 = mod_add(three_x0_2, curve_a, p);
        let w2 = mod_add(mod_add(x0, x0, p), x0, p);
        for r in 1..m {
            let wr = match r {
                1 => w1,
                2 => w2,
                3 => 1,
                _ => 0,
            };
            let mut conv = 0u64;
            for i in 1..r {
                conv = mod_add(conv, fp_mul_c(y_ser[i], y_ser[r - i], p, c), p);
            }
            y_ser[r] = fp_mul_c(mod_sub(wr, conv, p), inv_2y0, p, c);
        }
    }

    let max_e = d / 2;
    let mut pow_t = [[0u64; 10]; 6];
    pow_t[0][0] = 1;
    for e in 1..=max_e {
        for r in 0..m {
            let mut val = if pow_t[e - 1][r] == 0 {
                0
            } else {
                fp_mul_c(x0, pow_t[e - 1][r], p, c)
            };
            if r > 0 {
                val = mod_add(val, pow_t[e - 1][r - 1], p);
            }
            pow_t[e][r] = val;
        }
    }

    for col in 0..d {
        if col == 0 {
            mat[row_off][0] = 1;
            for r in 1..m {
                mat[row_off + r][0] = 0;
            }
        } else {
            let pole = col + 1;
            if pole.is_multiple_of(2) {
                let e = pole / 2;
                for r in 0..m {
                    mat[row_off + r][col] = pow_t[e][r];
                }
            } else {
                let e = (pole - 3) / 2;
                for r in 0..m {
                    let mut acc = 0u64;
                    for i in 0..=r {
                        let pe = pow_t[e][i];
                        if pe != 0 {
                            let term = if pe == 1 {
                                y_ser[r - i]
                            } else {
                                fp_mul_c(pe, y_ser[r - i], p, c)
                            };
                            acc = mod_add(acc, term, p);
                        }
                    }
                    mat[row_off + r][col] = acc;
                }
            }
        }
    }
}

#[inline]
pub fn basis_to_uv_small(d: usize, coeffs: &[u64; 10]) -> (SmallPoly, SmallPoly) {
    let mut u = SmallPoly {
        c: [0; 12],
        len: d / 2 + 1,
    };
    let mut v = SmallPoly {
        c: [0; 12],
        len: (d - 3) / 2 + 1,
    };
    u.c[0] = coeffs[0];
    for (col, &val) in coeffs.iter().enumerate().take(d).skip(1) {
        let pole = col + 1;
        if pole.is_multiple_of(2) {
            u.c[pole / 2] = val;
        } else {
            v.c[(pole - 3) / 2] = val;
        }
    }
    u.trim();
    v.trim();
    (u, v)
}

pub fn solve_square_systems_batched(
    k_tot: usize,
    mats: &mut [[[u64; 10]; 10]],
    rhss: &mut [[u64; 10]],
    sols: &mut [[u64; 10]],
    valid: &mut [bool],
    p: u64,
    c: &mut OpCounters,
) {
    let n_sys = mats.len();
    let mut piv_vals = [0u64; RR_BATCH];
    let mut piv_pref = [0u64; RR_BATCH];
    let mut piv_invs = [0u64; RR_BATCH];

    for col in 0..k_tot {
        for s in 0..n_sys {
            if !valid[s] {
                piv_vals[s] = 0;
                continue;
            }
            let mut piv_row = None;
            for (r_idx, row) in mats[s].iter().enumerate().take(k_tot).skip(col) {
                if row[col] != 0 {
                    piv_row = Some(r_idx);
                    break;
                }
            }
            if let Some(pr) = piv_row {
                if pr != col {
                    mats[s].swap(col, pr);
                    rhss[s].swap(col, pr);
                }
                piv_vals[s] = mats[s][col][col];
            } else {
                valid[s] = false;
                piv_vals[s] = 0;
            }
        }
        batch_inv_fp(
            &piv_vals[..n_sys],
            &mut piv_pref[..n_sys],
            &mut piv_invs[..n_sys],
            p,
            c,
        );
        for s in 0..n_sys {
            if !valid[s] {
                continue;
            }
            let inv_p = piv_invs[s];
            mats[s][col][col] = 1;
            for entry in mats[s][col].iter_mut().take(k_tot).skip(col + 1) {
                if *entry != 0 {
                    *entry = fp_mul_c(*entry, inv_p, p, c);
                }
            }
            rhss[s][col] = fp_mul_c(rhss[s][col], inv_p, p, c);

            let piv_row_copy = mats[s][col];
            let cr = rhss[s][col];
            for row in (col + 1)..k_tot {
                let factor = mats[s][row][col];
                if factor != 0 {
                    mats[s][row][col] = 0;
                    for (entry, &cj) in mats[s][row]
                        .iter_mut()
                        .zip(piv_row_copy.iter())
                        .take(k_tot)
                        .skip(col + 1)
                    {
                        if cj != 0 {
                            let sub_v = fp_mul_c(factor, cj, p, c);
                            *entry = mod_sub(*entry, sub_v, p);
                        }
                    }
                    if cr != 0 {
                        let sub_r = fp_mul_c(factor, cr, p, c);
                        rhss[s][row] = mod_sub(rhss[s][row], sub_r, p);
                    }
                }
            }
        }
    }

    for s in 0..n_sys {
        if !valid[s] {
            continue;
        }
        for col in (0..k_tot).rev() {
            let mut acc = rhss[s][col];
            for j in (col + 1)..k_tot {
                let aij = mats[s][col][j];
                if aij != 0 && sols[s][j] != 0 {
                    acc = mod_sub(acc, fp_mul_c(aij, sols[s][j], p, c), p);
                }
            }
            sols[s][col] = acc;
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub fn build_rr_section_batch(
    curve: &Curve,
    spec: &RrPadeSpec,
    walkers_pt: &mut [(u64, u64)],
    walkers_ab: &mut [(u64, u64)],
    step_pt: (u64, u64),
    step_ab: (u64, u64),
    q_pt: Point,
    dens: &mut [u64],
    pref: &mut [u64],
    invs: &mut [u64],
    two_ys: &mut [u64],
    out_buf: &mut Vec<BuiltSection>,
    rng: &mut SplitMix64,
    c: &mut OpCounters,
) -> Option<(u64, u64)> {
    out_buf.clear();
    let p = curve.p;
    let r = curve.r;
    let d = spec.d;
    let k_probes = spec.probe_mults.len();
    let k_tot = spec.total_contact();
    let n_walkers = RR_BATCH * k_probes;

    for i in 0..n_walkers {
        dens[i] = mod_sub(step_pt.0, walkers_pt[i].0, p);
    }
    batch_inv_fp(&dens[..n_walkers], &mut pref[..n_walkers], &mut invs[..n_walkers], p, c);
    for i in 0..n_walkers {
        if dens[i] == 0 {
            let np = curve.add_counted(
                Point::Affine {
                    x: walkers_pt[i].0,
                    y: walkers_pt[i].1,
                },
                Point::Affine {
                    x: step_pt.0,
                    y: step_pt.1,
                },
                c,
            );
            if let Point::Affine { x, y } = np {
                walkers_pt[i] = (x, y);
                walkers_ab[i].0 = mod_add(walkers_ab[i].0, step_ab.0, r);
                walkers_ab[i].1 = mod_add(walkers_ab[i].1, step_ab.1, r);
            } else {
                loop {
                    let na = rng.next_range(r - 1) + 1;
                    let nb = rng.next_range(r - 1) + 1;
                    let rp = curve.add_counted(
                        curve.scalar_mul_counted(na, curve.g, c),
                        curve.scalar_mul_counted(nb, q_pt, c),
                        c,
                    );
                    if let Point::Affine { x, y } = rp {
                        walkers_pt[i] = (x, y);
                        walkers_ab[i] = (na, nb);
                        break;
                    }
                }
            }
        } else {
            let (x1, y1) = walkers_pt[i];
            let lam = fp_mul_c(mod_sub(step_pt.1, y1, p), invs[i], p, c);
            let x3 = mod_sub(mod_sub(fp_sqr_c(lam, p, c), x1, p), step_pt.0, p);
            let y3 = mod_sub(fp_mul_c(lam, mod_sub(x1, x3, p), p, c), y1, p);
            walkers_pt[i] = (x3, y3);
            walkers_ab[i].0 = mod_add(walkers_ab[i].0, step_ab.0, r);
            walkers_ab[i].1 = mod_add(walkers_ab[i].1, step_ab.1, r);
        }
    }

    let need_inv_2y = spec.probe_mults.iter().any(|&m| m >= 2);
    if need_inv_2y {
        for i in 0..n_walkers {
            let mj = spec.probe_mults[i % k_probes];
            two_ys[i] = if mj >= 2 {
                mod_add(walkers_pt[i].1, walkers_pt[i].1, p)
            } else {
                0
            };
        }
        batch_inv_fp(&two_ys[..n_walkers], &mut pref[..n_walkers], &mut invs[..n_walkers], p, c);
    }

    let mut mats = [[[0u64; 10]; 10]; RR_BATCH];
    let mut rhss = [[0u64; 10]; RR_BATCH];
    let mut sols = [[0u64; 10]; RR_BATCH];
    let mut free_tail = [[0u64; 10]; RR_BATCH];
    let mut valid = [true; RR_BATCH];

    for s in 0..RR_BATCH {
        let base = s * k_probes;
        for q1 in 0..k_probes {
            if walkers_pt[base + q1].1 == 0 {
                valid[s] = false;
            }
            for q2 in (q1 + 1)..k_probes {
                if walkers_pt[base + q1].0 == walkers_pt[base + q2].0 {
                    valid[s] = false;
                }
            }
        }
        if !valid[s] {
            continue;
        }
        let mut row_off = 0usize;
        for q_idx in 0..k_probes {
            let mj = spec.probe_mults[q_idx];
            let (px, py) = walkers_pt[base + q_idx];
            let inv_2y = if mj >= 2 { invs[base + q_idx] } else { 0 };
            fill_osculating_rows(
                d,
                px,
                py,
                inv_2y,
                mj,
                curve.a,
                p,
                &mut mats[s],
                row_off,
                c,
            );
            row_off += mj;
        }
        free_tail[s][d - 1] = 1;
        for entry in free_tail[s].iter_mut().take(d - 1).skip(k_tot) {
            *entry = rng.next_range(p - 1) + 1;
        }
        for row in 0..k_tot {
            let mut sum_rhs = 0u64;
            for col in k_tot..d {
                let a_rc = mats[s][row][col];
                let fc = free_tail[s][col];
                if a_rc != 0 && fc != 0 {
                    let term = if fc == 1 {
                        a_rc
                    } else {
                        fp_mul_c(a_rc, fc, p, c)
                    };
                    sum_rhs = mod_add(sum_rhs, term, p);
                }
            }
            rhss[s][row] = mod_neg(sum_rhs, p);
        }
    }

    let pre_valid = valid;
    solve_square_systems_batched(
        k_tot,
        &mut mats,
        &mut rhss,
        &mut sols,
        &mut valid,
        p,
        c,
    );

    for s in 0..RR_BATCH {
        if pre_valid[s] && !valid[s] {
            let base = s * k_probes;
            let mut sum_a = 0u64;
            let mut sum_b = 0u64;
            let mut check_pt = Point::Infinity;
            for q_idx in 0..k_probes {
                let mj = spec.probe_mults[q_idx] as u64;
                let (pa, pb) = walkers_ab[base + q_idx];
                c.fr_mul += 2;
                sum_a = mod_add(sum_a, mod_mul(mj, pa, r), r);
                sum_b = mod_add(sum_b, mod_mul(mj, pb, r), r);
                let pt = Point::Affine {
                    x: walkers_pt[base + q_idx].0,
                    y: walkers_pt[base + q_idx].1,
                };
                check_pt = curve.add_raw(check_pt, curve.scalar_mul_raw(mj, pt));
            }
            if check_pt == Point::Infinity && sum_b != 0 {
                return Some((sum_a, sum_b));
            }
        }
    }

    let mut raw_sections = [(
        SmallPoly::zero(),
        SmallPoly::zero(),
        SmallPoly::zero(),
        0u64,
        0u64,
    ); RR_BATCH];
    let mut lcs = [0u64; RR_BATCH];
    let mut n_out = 0usize;

    for s in 0..RR_BATCH {
        if !valid[s] {
            continue;
        }
        let mut full_c = [0u64; 10];
        full_c[..k_tot].copy_from_slice(&sols[s][..k_tot]);
        full_c[k_tot..d].copy_from_slice(&free_tail[s][k_tot..d]);
        let (u, v) = basis_to_uv_small(d, &full_c);
        if v.is_zero() || u.has_common_root_with(&v, p, c) {
            continue;
        }
        let mut quot = u.norm_weierstrass(&v, curve.a, curve.b, p, c);
        if quot.degree() != d {
            continue;
        }

        let base = s * k_probes;
        let mut div_ok = true;
        let mut sum_a = 0u64;
        let mut sum_b = 0u64;
        for q_idx in 0..k_probes {
            let mj = spec.probe_mults[q_idx];
            let px = walkers_pt[base + q_idx].0;
            for _ in 0..mj {
                let rem = quot.div_by_linear_in_place(px, p, c);
                if rem != 0 {
                    div_ok = false;
                    break;
                }
            }
            if !div_ok {
                break;
            }
            let mj_u = mj as u64;
            c.fr_mul += 2;
            sum_a = mod_add(sum_a, mod_mul(mj_u, walkers_ab[base + q_idx].0, r), r);
            sum_b = mod_add(sum_b, mod_mul(mj_u, walkers_ab[base + q_idx].1, r), r);
        }
        if !div_ok || quot.is_zero() || quot.degree() != spec.residual_deg() {
            continue;
        }
        lcs[n_out] = quot.c[quot.len - 1];
        raw_sections[n_out] = (u, v, quot, sum_a, sum_b);
        n_out += 1;
    }

    let mut lc_pref = [0u64; RR_BATCH];
    let mut lc_invs = [0u64; RR_BATCH];
    batch_inv_fp(&lcs[..n_out], &mut lc_pref[..n_out], &mut lc_invs[..n_out], p, c);

    for idx in 0..n_out {
        let (u, v, quot, probe_a, probe_b) = raw_sections[idx];
        let g_monic = quot.make_monic_with_inv(lc_invs[idx], p, c);
        out_buf.push(BuiltSection {
            u,
            v,
            g_monic,
            probe_a,
            probe_b,
        });
    }
    None
}

pub fn rr_fb_size(p: u64) -> usize {
    let raw = ((p as f64).powf(0.25) / 2.0).round() as usize * 2;
    raw.max(8)
}

pub fn rr_deg2_fb_size(p: u64) -> usize {
    let raw = ((p as f64).sqrt() * 2.0).round() as usize;
    raw.max(32)
}

pub fn solve_rr_pade_dlp(
    curve: &Curve,
    volcano: Option<&VolcanoCurve>,
    phi_folded: bool,
    spec: &RrPadeSpec,
    fb_b_override: Option<usize>,
    q: Point,
    seed: u64,
) -> IcSolveResult {
    let mut res = IcSolveResult::default();
    let p = curve.p;
    let r = curve.r;
    let mut fb_b = fb_b_override.unwrap_or_else(|| rr_fb_size(p));
    if !fb_b.is_multiple_of(2) {
        fb_b += 1;
    }
    res.fb_b = fb_b;

    let t_tb = Instant::now();
    let fb = if let Some(vc) = volcano {
        vc.folded_factor_base(fb_b / 2, &mut res.tb_counters)
    } else {
        curve.coordinate_factor_base(fb_b, &mut res.tb_counters)
    };
    let fb_xs: Vec<u64> = fb.iter().map(|&(x, _)| x).collect();
    let splitter = SubproductSplitter::build(fb_xs, p, &mut res.tb_counters);
    res.tb_ns = t_tb.elapsed().as_nanos() as u64;
    res.table_bytes_est = splitter.byte_size() + fb.len() * std::mem::size_of::<(u64, u64)>();

    let mut rng = SplitMix64::new(seed);
    let k_probes = spec.probe_mults.len();
    let n_walkers = RR_BATCH * k_probes;
    let mut walkers_pt = Vec::with_capacity(n_walkers);
    let mut walkers_ab = Vec::with_capacity(n_walkers);
    while walkers_pt.len() < n_walkers {
        let a = rng.next_range(r - 1) + 1;
        let b = rng.next_range(r - 1) + 1;
        let pt = curve.add_counted(
            curve.scalar_mul_counted(a, curve.g, &mut res.sr_counters),
            curve.scalar_mul_counted(b, q, &mut res.sr_counters),
            &mut res.sr_counters,
        );
        if let Point::Affine { x, y } = pt {
            if y != 0 {
                walkers_pt.push((x, y));
                walkers_ab.push((a, b));
            }
        }
    }
    let (step_pt, step_ab) = loop {
        let sa = rng.next_range(r - 1) + 1;
        let sb = rng.next_range(r - 1) + 1;
        let pt = curve.add_counted(
            curve.scalar_mul_counted(sa, curve.g, &mut res.sr_counters),
            curve.scalar_mul_counted(sb, q, &mut res.sr_counters),
            &mut res.sr_counters,
        );
        if let Point::Affine { x, y } = pt {
            if y != 0 {
                break ((x, y), (sa, sb));
            }
        }
    };

    let mut dens = vec![0u64; n_walkers];
    let mut pref = vec![0u64; n_walkers];
    let mut invs = vec![0u64; n_walkers];
    let mut two_ys = vec![0u64; n_walkers];
    let mut sec_buf = Vec::with_capacity(RR_BATCH);
    let mut pending_sections: Vec<BuiltSection> = Vec::with_capacity(2 * RR_BATCH);
    let mut cands_buf: Vec<SmallPoly> = Vec::with_capacity(2 * RR_BATCH);

    let mut echelon = SparseEchelon::new(r);
    let max_batches = 2_000_000u64;
    let lambda_opt = volcano.and_then(|vc| if phi_folded { Some(vc.lambda) } else { None });
    let is_deg2 = spec.residual_deg() == 2;

    for batch_idx in 0..max_batches {
        let t_sr = Instant::now();
        let direct_rel = build_rr_section_batch(
            curve,
            spec,
            &mut walkers_pt,
            &mut walkers_ab,
            step_pt,
            step_ab,
            q,
            &mut dens,
            &mut pref,
            &mut invs,
            &mut two_ys,
            &mut sec_buf,
            &mut rng,
            &mut res.sr_counters,
        );
        if let Some((da, db)) = direct_rel {
            res.search_ns += t_sr.elapsed().as_nanos() as u64;
            let t_la = Instant::now();
            let rel = Relation::from_mod_terms(Vec::new(), da, db, r);
            if let Some(x) = echelon.insert(rel, &mut res.la_counters) {
                res.la_ns += t_la.elapsed().as_nanos() as u64;
                res.recovered_x = Some(x);
                res.echelon_pivots = echelon.pivot_count();
                res.peak_rss_kb = peak_rss_kb();
                return res;
            }
            res.la_ns += t_la.elapsed().as_nanos() as u64;
            continue;
        }
        res.trials += sec_buf.len() as u64;
        if is_deg2 {
            for &sec in &sec_buf {
                let g0 = sec.g_monic.c[0];
                let g1 = sec.g_monic.c[1];
                let g1_2 = fp_sqr_c(g1, p, &mut res.sr_counters);
                let four_g0 = mod_add(mod_add(g0, g0, p), mod_add(g0, g0, p), p);
                let disc = mod_sub(g1_2, four_g0, p);
                res.sr_counters.fp_sqr += (64 - p.leading_zeros()) as u64;
                if disc == 0 || mod_pow(disc, (p - 1) / 2, p) == 1 {
                    pending_sections.push(sec);
                }
            }
        } else {
            pending_sections.extend_from_slice(&sec_buf);
        }
        if pending_sections.len() < RR_BATCH && batch_idx + 1 < max_batches {
            res.search_ns += t_sr.elapsed().as_nanos() as u64;
            continue;
        }
        cands_buf.clear();
        for s in &pending_sections {
            cands_buf.push(s.g_monic);
        }
        let splits = splitter.split_batch(&cands_buf, p, &mut res.sr_counters);
        res.search_ns += t_sr.elapsed().as_nanos() as u64;

        let t_la = Instant::now();
        for (sec, split_opt) in pending_sections.drain(..).zip(splits) {
            let Some(root_mults) = split_opt else {
                continue;
            };
            let mut mod_terms: Vec<(usize, u64)> = Vec::with_capacity(root_mults.len());
            let mut sign_ok = true;
            for (fb_idx, mu) in root_mults {
                let (xi, yi) = fb[fb_idx];
                let ux = sec.u.eval_horner(xi, p, &mut res.la_counters);
                let vx = sec.v.eval_horner(xi, p, &mut res.la_counters);
                let yvx = fp_mul_c(yi, vx, p, &mut res.la_counters);
                let eps: i64 = if mod_add(ux, yvx, p) == 0 {
                    1
                } else if mod_sub(ux, yvx, p) == 0 {
                    -1
                } else {
                    sign_ok = false;
                    break;
                };
                let signed_mu = eps * (mu as i64);
                let base_coeff = if signed_mu >= 0 {
                    (signed_mu as u64) % r
                } else {
                    mod_neg(((-signed_mu) as u64) % r, r)
                };
                if let Some(lam) = lambda_opt {
                    let col = fb_idx / 2;
                    let c_val = if fb_idx % 2 == 0 {
                        base_coeff
                    } else {
                        res.la_counters.fr_mul += 1;
                        mod_mul(base_coeff, lam, r)
                    };
                    mod_terms.push((col, c_val));
                } else {
                    mod_terms.push((fb_idx, base_coeff));
                }
            }
            if !sign_ok {
                continue;
            }
            let rel = Relation::from_mod_terms(mod_terms, sec.probe_a, sec.probe_b, r);
            res.full_relations += 1;
            if let Some(x) = echelon.insert(rel, &mut res.la_counters) {
                res.la_ns += t_la.elapsed().as_nanos() as u64;
                res.recovered_x = Some(x);
                res.echelon_pivots = echelon.pivot_count();
                res.peak_rss_kb = peak_rss_kb();
                return res;
            }
        }
        res.la_ns += t_la.elapsed().as_nanos() as u64;
    }

    res.echelon_pivots = echelon.pivot_count();
    res.peak_rss_kb = peak_rss_kb();
    res
}

#[derive(Clone, Debug)]
pub struct CensusRow {
    pub stream: &'static str,
    pub curve_id: &'static str,
    pub bits: u32,
    pub p: u64,
    pub r: u64,
    pub fb_b: usize,
    pub d: usize,
    pub k_probes: usize,
    pub m0: usize,
    pub delta: usize,
    pub trials: u64,
    pub rr_splits: u64,
    pub unif_splits: u64,
    pub verified_relations: u64,
    pub rr_prob: f64,
    pub unif_prob: f64,
    pub theory_unif_prob: f64,
    pub theory_rr_prob: f64,
    pub rr_fp_muls: u64,
    pub rels_per_1e6_fp_muls: f64,
}

impl CensusRow {
    pub fn to_json(&self) -> String {
        format!(
            concat!(
                "{{\"stream\":\"{}\",\"curve_id\":\"{}\",\"bits\":{},\"p\":{},\"r\":{},",
                "\"fb_b\":{},\"d\":{},\"k_probes\":{},\"m0\":{},\"delta\":{},",
                "\"trials\":{},\"rr_splits\":{},\"unif_splits\":{},\"verified_relations\":{},",
                "\"rr_prob\":{:.9},\"unif_prob\":{:.9},\"theory_unif_prob\":{:.9},\"theory_rr_prob\":{:.9},",
                "\"rr_fp_muls\":{},\"rels_per_1e6_fp_muls\":{:.4}}}"
            ),
            self.stream,
            self.curve_id,
            self.bits,
            self.p,
            self.r,
            self.fb_b,
            self.d,
            self.k_probes,
            self.m0,
            self.delta,
            self.trials,
            self.rr_splits,
            self.unif_splits,
            self.verified_relations,
            self.rr_prob,
            self.unif_prob,
            self.theory_unif_prob,
            self.theory_rr_prob,
            self.rr_fp_muls,
            self.rels_per_1e6_fp_muls,
        )
    }
}

fn factorial_f64(n: usize) -> f64 {
    let mut acc = 1.0f64;
    for i in 2..=n {
        acc *= i as f64;
    }
    acc
}

pub struct CensusContext {
    pub fb_b: usize,
    pub fb: Vec<(u64, u64)>,
    pub splitter: SubproductSplitter,
}

impl CensusContext {
    pub fn build(curve: &Curve) -> Self {
        let fb_b = ((curve.p as f64 / 16.0).round() as usize).clamp(16, 1024);
        let mut setup_c = OpCounters::default();
        let fb = curve.coordinate_factor_base(fb_b, &mut setup_c);
        let fb_xs: Vec<u64> = fb.iter().map(|&(x, _)| x).collect();
        let splitter = SubproductSplitter::build(fb_xs, curve.p, &mut setup_c);
        Self {
            fb_b,
            fb,
            splitter,
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub fn run_splitting_census_cell(
    stream: &'static str,
    curve: &Curve,
    ctx: &CensusContext,
    d: usize,
    probe_mults: &'static [usize],
    target_trials: usize,
    seed: u64,
) -> CensusRow {
    let p = curve.p;
    let r = curve.r;
    let fb_b = ctx.fb_b;
    let spec = RrPadeSpec {
        name: "census",
        d,
        probe_mults,
    };
    let k_probes = probe_mults.len();
    let m0 = probe_mults[0];
    let delta = spec.residual_deg();

    let mut rng = SplitMix64::new(seed);
    let q_pt = curve.scalar_mul_raw(rng.next_range(r - 3) + 2, curve.g);
    let n_walkers = RR_BATCH * k_probes;
    let mut walkers_pt = Vec::with_capacity(n_walkers);
    let mut walkers_ab = Vec::with_capacity(n_walkers);
    while walkers_pt.len() < n_walkers {
        let a = rng.next_range(r - 1) + 1;
        let b = rng.next_range(r - 1) + 1;
        let pt = curve.add_raw(curve.scalar_mul_raw(a, curve.g), curve.scalar_mul_raw(b, q_pt));
        if let Point::Affine { x, y } = pt {
            if y != 0 {
                walkers_pt.push((x, y));
                walkers_ab.push((a, b));
            }
        }
    }
    let (step_pt, step_ab) = loop {
        let sa = rng.next_range(r - 1) + 1;
        let sb = rng.next_range(r - 1) + 1;
        let pt = curve.add_raw(curve.scalar_mul_raw(sa, curve.g), curve.scalar_mul_raw(sb, q_pt));
        if let Point::Affine { x, y } = pt {
            if y != 0 {
                break ((x, y), (sa, sb));
            }
        }
    };

    let mut dens = vec![0u64; n_walkers];
    let mut pref = vec![0u64; n_walkers];
    let mut invs = vec![0u64; n_walkers];
    let mut two_ys = vec![0u64; n_walkers];
    let mut sec_buf = Vec::with_capacity(RR_BATCH);

    let mut rr_c = OpCounters::default();
    let mut unif_c = OpCounters::default();
    let mut trials = 0u64;
    let mut rr_splits = 0u64;
    let mut unif_splits = 0u64;
    let mut verified_relations = 0u64;

    while (trials as usize) < target_trials {
        let _ = build_rr_section_batch(
            curve,
            &spec,
            &mut walkers_pt,
            &mut walkers_ab,
            step_pt,
            step_ab,
            q_pt,
            &mut dens,
            &mut pref,
            &mut invs,
            &mut two_ys,
            &mut sec_buf,
            &mut rng,
            &mut rr_c,
        );
        if sec_buf.is_empty() {
            continue;
        }
        let batch_n = sec_buf.len().min(target_trials - trials as usize);
        let cands: Vec<SmallPoly> = sec_buf[..batch_n].iter().map(|s| s.g_monic).collect();
        let rr_out = ctx.splitter.split_batch(&cands, p, &mut rr_c);

        let mut unif_cands = Vec::with_capacity(batch_n);
        for _ in 0..batch_n {
            let mut sp = SmallPoly {
                c: [0; 12],
                len: delta + 1,
            };
            for j in 0..delta {
                sp.c[j] = rng.next_range(p);
            }
            sp.c[delta] = 1;
            unif_cands.push(sp);
        }
        let unif_out = ctx.splitter.split_batch(&unif_cands, p, &mut unif_c);

        trials += batch_n as u64;
        for u_hit in unif_out {
            if u_hit.is_some() {
                unif_splits += 1;
            }
        }

        for (sec, hit_opt) in sec_buf[..batch_n].iter().zip(rr_out) {
            let Some(root_mults) = hit_opt else {
                continue;
            };
            rr_splits += 1;
            let mut sum_pt = curve.add_raw(
                curve.scalar_mul_raw(sec.probe_a, curve.g),
                curve.scalar_mul_raw(sec.probe_b, q_pt),
            );
            let mut ok = true;
            for (fb_idx, mu) in root_mults {
                let (xi, yi) = ctx.fb[fb_idx];
                let ux = sec.u.eval_horner(xi, p, &mut rr_c);
                let vx = sec.v.eval_horner(xi, p, &mut rr_c);
                let yvx = fp_mul_c(yi, vx, p, &mut rr_c);
                let pt_fb = if mod_add(ux, yvx, p) == 0 {
                    Point::Affine { x: xi, y: yi }
                } else if mod_sub(ux, yvx, p) == 0 {
                    Point::Affine {
                        x: xi,
                        y: mod_neg(yi, p),
                    }
                } else {
                    ok = false;
                    break;
                };
                sum_pt = curve.add_raw(sum_pt, curve.scalar_mul_raw(mu as u64, pt_fb));
            }
            if ok && sum_pt == Point::Infinity {
                verified_relations += 1;
            }
        }
    }

    let ratio_bp = (fb_b as f64) / (p as f64);
    let theory_unif_prob = ratio_bp.powi(delta as i32) / factorial_f64(delta);
    let theory_rr_prob =
        (2.0f64).powi(delta as i32) * ((p as f64) / (r as f64)) * theory_unif_prob;
    let rr_fp_muls = rr_c.fp_ops(30);
    let rels_per_1e6 = if rr_fp_muls > 0 {
        (verified_relations as f64) * 1_000_000.0 / (rr_fp_muls as f64)
    } else {
        0.0
    };

    CensusRow {
        stream,
        curve_id: curve.id,
        bits: curve.bits,
        p,
        r,
        fb_b,
        d,
        k_probes,
        m0,
        delta,
        trials,
        rr_splits,
        unif_splits,
        verified_relations,
        rr_prob: (rr_splits as f64) / (trials as f64),
        unif_prob: (unif_splits as f64) / (trials as f64),
        theory_unif_prob,
        theory_rr_prob,
        rr_fp_muls,
        rels_per_1e6_fp_muls: rels_per_1e6,
    }
}
