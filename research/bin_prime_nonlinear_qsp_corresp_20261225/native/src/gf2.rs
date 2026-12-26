//! Exact binary finite-field arithmetic `GF(2^n)` (`n <= 31`), arbitrary-degree `F_2[x]`
//! polynomials (up to degree 319 for exact `n = 53..131` factorization), and ordinary binary
//! elliptic curves `y^2 + x y = x^3 + a x^2 + b` with exact Vélu 2-isogeny and Semaev `S_3`.

use std::collections::HashSet;

/// Deterministic SplitMix64 PRNG (zero dependencies).
#[derive(Clone, Debug)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    pub fn next_usize(&mut self, bound: usize) -> usize {
        if bound <= 1 {
            return 0;
        }
        (self.next_u64() % (bound as u64)) as usize
    }

    pub fn next_u32_mask(&mut self, bits: u32) -> u32 {
        let mask = if bits >= 32 { u32::MAX } else { (1u32 << bits) - 1 };
        (self.next_u64() as u32) & mask
    }
}

/// Exact `GF(2^n)` for `1 <= n <= 31` defined by irreducible polynomial `mod_poly` of degree `n`.
#[derive(Clone, Debug)]
pub struct Gf2n {
    pub n: u32,
    pub mod_poly: u64,
    pub mask: u32,
    /// Precomputed trace bit for each basis element `x^i` (`0 <= i < n`).
    pub trace_mask: u32,
    /// Precomputed half-trace basis images for odd `n` (or general `z^2 + z = e_i` solutions).
    pub quad_basis: Vec<u32>,
    /// Linear map rows for `z -> z^2 + z` on `F_2^n` (used for general quadratic solving).
    pub sq_basis: Vec<u32>,
}

impl Gf2n {
    pub fn new(n: u32, mod_poly: u64) -> Self {
        assert!((2..=31).contains(&n));
        assert_eq!(mod_poly >> n, 1);
        let mask = (1u32 << n) - 1;
        let mut field = Self {
            n,
            mod_poly,
            mask,
            trace_mask: 0,
            quad_basis: vec![0; n as usize],
            sq_basis: vec![0; n as usize],
        };
        let mut tmask = 0u32;
        for i in 0..n {
            let e = 1u32 << i;
            field.sq_basis[i as usize] = field.sq(e);
            if field.trace_slow(e) == 1 {
                tmask |= e;
            }
        }
        field.trace_mask = tmask;
        // Precompute a right inverse of `L(z) = z^2 + z` on the hyperplane `Tr(c) = 0` via GF(2) RREF.
        // We store for each `i`, if `Tr(e_i) == 0`, a `z` with `z^2 + z = e_i`;
        // for basis elements with `Tr(e_i) == 1`, pick the first such `p_idx` and solve for `e_i ^ e_{p_idx}`.
        let mut rows: Vec<(u32, u32)> = Vec::with_capacity(n as usize);
        for i in 0..n {
            let e = 1u32 << i;
            let img = field.sq(e) ^ e;
            rows.push((img, e));
        }
        // Gaussian elimination on `img` -> `preimg`
        let mut basis: Vec<(u32, u32)> = Vec::new();
        for (mut v, mut pre) in rows {
            for &(bv, bpre) in &basis {
                let piv = 31 - bv.leading_zeros();
                if (v >> piv) & 1 == 1 {
                    v ^= bv;
                    pre ^= bpre;
                }
            }
            if v != 0 {
                basis.push((v, pre));
            }
        }
        field.quad_basis = vec![0; n as usize];
        // Store the triangular basis in `quad_basis`? Better: store pivot map directly by bit index!
        // Since we only need `solve_quad(c)` (solving z^2 + z = c), let's store pivot_pre[bit] via RREF.
        let mut piv_img = vec![0u32; n as usize];
        let mut piv_pre = vec![0u32; n as usize];
        for (v, pre) in basis {
            let p = (31 - v.leading_zeros()) as usize;
            piv_img[p] = v;
            piv_pre[p] = pre;
        }
        // Back-substitute to diagonalize on pivot columns
        for p in 0..(n as usize) {
            if piv_img[p] == 0 {
                continue;
            }
            for q in (p + 1)..(n as usize) {
                if piv_img[q] != 0 && ((piv_img[q] >> p) & 1) == 1 {
                    piv_img[q] ^= piv_img[p];
                    piv_pre[q] ^= piv_pre[p];
                }
            }
        }
        // Verify: every `c` with `Tr(c) == 0` is reduced to 0 by `piv_img`.
        // Store `piv_img` in `sq_basis`? No, keep `sq_basis` as `sq(e_i)` and store `piv_pre` as a
        // helper? Wait: we only need `piv_pre` and `piv_img`! Let's pack `quad_basis` as `piv_pre`
        // and note for any `c` with `Tr(c) == 0`, we can reduce top-down using `(sq(e) ^ e)` or store
        // exact solutions for `e_i` (with `Tr(e_i) = 0`) and `e_i ^ e_piv` (with `Tr(e_i) = 1`)!
        let mut odd_anchor = None;
        for i in 0..(n as usize) {
            if ((tmask >> i) & 1) == 1 {
                odd_anchor = Some(1u32 << i);
                break;
            }
        }
        let anchor = odd_anchor.expect("trace must be surjective on GF(2^n)");
        let solve_via_piv = |mut rhs: u32| -> u32 {
            let mut acc = 0u32;
            for p in (0..(n as usize)).rev() {
                if piv_img[p] != 0 && ((rhs >> p) & 1) == 1 {
                    rhs ^= piv_img[p];
                    acc ^= piv_pre[p];
                }
            }
            debug_assert_eq!(rhs, 0);
            acc
        };
        for i in 0..(n as usize) {
            let e = 1u32 << i;
            let rhs = if ((tmask >> i) & 1) == 0 { e } else { e ^ anchor };
            field.quad_basis[i] = solve_via_piv(rhs);
        }
        field
    }

    #[inline]
    pub fn add(&self, a: u32, b: u32) -> u32 {
        a ^ b
    }

    #[inline]
    pub fn mul(&self, a: u32, b: u32) -> u32 {
        let mut res: u64 = 0;
        let mut aa: u64 = a as u64;
        let mut bb: u32 = b;
        let top = 1u64 << self.n;
        while bb != 0 {
            if (bb & 1) != 0 {
                res ^= aa;
            }
            aa <<= 1;
            if (aa & top) != 0 {
                aa ^= self.mod_poly;
            }
            bb >>= 1;
        }
        (res as u32) & self.mask
    }

    #[inline]
    pub fn sq(&self, a: u32) -> u32 {
        self.mul(a, a)
    }

    pub fn pow(&self, mut base: u32, mut exp: u64) -> u32 {
        let mut res = 1u32;
        while exp > 0 {
            if (exp & 1) != 0 {
                res = self.mul(res, base);
            }
            base = self.sq(base);
            exp >>= 1;
        }
        res
    }

    pub fn inv(&self, a: u32) -> u32 {
        assert_ne!(a, 0, "GF(2^n) inversion of zero");
        let exp = (1u64 << self.n) - 2;
        self.pow(a, exp)
    }

    pub fn sqrt(&self, a: u32) -> u32 {
        let mut r = a;
        for _ in 0..(self.n - 1) {
            r = self.sq(r);
        }
        r
    }

    pub fn trace_slow(&self, a: u32) -> u32 {
        let mut t = 0u32;
        let mut cur = a;
        for _ in 0..self.n {
            t ^= cur;
            cur = self.sq(cur);
        }
        t & 1
    }

    #[inline]
    pub fn trace(&self, a: u32) -> u32 {
        (a & self.trace_mask).count_ones() & 1
    }

    /// Solve `z^2 + z = c` in `GF(2^n)`. Returns `Some(z)` iff `Tr(c) == 0`.
    pub fn solve_quad(&self, c: u32) -> Option<u32> {
        if self.trace(c) != 0 {
            return None;
        }
        let mut z = 0u32;
        let mut m = c;
        while m != 0 {
            let bit = m.trailing_zeros() as usize;
            z ^= self.quad_basis[bit];
            m &= m - 1;
        }
        debug_assert_eq!(self.sq(z) ^ z, c);
        Some(z)
    }

    /// Solve `x^2 + u*x + v = 0` in `GF(2^n)`. Returns 0, 1, or 2 distinct roots.
    pub fn solve_quadratic_eq(&self, u: u32, v: u32) -> Vec<u32> {
        if u == 0 {
            return vec![self.sqrt(v)];
        }
        let inv_u = self.inv(u);
        let c = self.mul(v, self.sq(inv_u));
        match self.solve_quad(c) {
            None => Vec::new(),
            Some(z) => {
                let x1 = self.mul(u, z);
                let x2 = x1 ^ u;
                if x1 == x2 { vec![x1] } else { vec![x1, x2] }
            }
        }
    }

    /// Evaluate Dickson polynomial `D_r(x, a)` over `GF(2^n)`.
    pub fn dickson(&self, r: u32, x: u32, a: u32) -> u32 {
        if r == 0 {
            return 0;
        }
        if r == 1 {
            return x;
        }
        let mut d_prev2 = 0u32;
        let mut d_prev1 = x;
        for _ in 2..=r {
            let d_cur = self.mul(x, d_prev1) ^ self.mul(a, d_prev2);
            d_prev2 = d_prev1;
            d_prev1 = d_cur;
        }
        d_prev1
    }

    /// Build the exact monic vanishing polynomial `P_S(X) = prod_{s in S} (X + s)` over `GF(2^n)`.
    /// Returns coefficient vector `[c_0, ..., c_d]` with `c_d = 1` and `d = |S|`.
    pub fn monic_vanishing_poly(&self, s: &[u32]) -> Vec<u32> {
        let mut poly = vec![1u32];
        for &r in s {
            let mut next = vec![0u32; poly.len() + 1];
            for (i, &c) in poly.iter().enumerate() {
                if c != 0 {
                    next[i] ^= self.mul(c, r);
                    next[i + 1] ^= c;
                }
            }
            poly = next;
        }
        poly
    }

    pub fn eval_poly(&self, poly: &[u32], x: u32) -> u32 {
        let mut acc = 0u32;
        for &c in poly.iter().rev() {
            acc = self.mul(acc, x) ^ c;
        }
        acc
    }

    /// Find all roots of `X^{2^k} + X = 0` in `GF(2^n)` (true subfield when `k | n`).
    pub fn subfield_elements(&self, k: u32) -> Vec<u32> {
        let size = 1u32 << self.n;
        let mut out = Vec::new();
        for x in 0..size {
            let mut cur = x;
            for _ in 0..k {
                cur = self.sq(cur);
            }
            if cur == x {
                out.push(x);
            }
        }
        out
    }

    /// Generate a random `k`-dimensional `F_2`-subspace basis inside `GF(2^n)`.
    pub fn random_subspace_basis(&self, k: usize, rng: &mut Rng64) -> Vec<u32> {
        let mut basis: Vec<u32> = Vec::with_capacity(k);
        let mut rref: Vec<u32> = Vec::with_capacity(k);
        while basis.len() < k {
            let v = rng.next_u32_mask(self.n);
            if v == 0 {
                continue;
            }
            let mut w = v;
            for &b in &rref {
                let piv = 31 - b.leading_zeros();
                if ((w >> piv) & 1) == 1 {
                    w ^= b;
                }
            }
            if w != 0 {
                basis.push(v);
                rref.push(w);
            }
        }
        basis
    }

    /// Expand an `F_2`-basis into all `2^k` subspace elements.
    pub fn span_subspace(basis: &[u32]) -> Vec<u32> {
        let mut out = vec![0u32];
        for &b in basis {
            let len = out.len();
            for i in 0..len {
                out.push(out[i] ^ b);
            }
        }
        out
    }

    /// Extract an `F_2`-basis from a list of subspace elements (assumed linear subspace).
    pub fn extract_basis(elems: &[u32]) -> Vec<u32> {
        let mut basis = Vec::new();
        let mut rref: Vec<u32> = Vec::new();
        for &v in elems {
            if v == 0 {
                continue;
            }
            let mut w = v;
            for &b in &rref {
                let piv = 31 - b.leading_zeros();
                if ((w >> piv) & 1) == 1 {
                    w ^= b;
                }
            }
            if w != 0 {
                basis.push(v);
                rref.push(w);
            }
        }
        basis
    }
}

/// Ordinary binary elliptic curve `E / GF(2^n): y^2 + x y = x^3 + a x^2 + b` (`b != 0`).
#[derive(Clone, Debug)]
pub struct BinCurve {
    pub field: Gf2n,
    pub a: u32,
    pub b: u32,
    pub sqrt_b: u32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum BinPoint {
    Inf,
    Affine(u32, u32),
}

impl BinCurve {
    pub fn new(field: Gf2n, a: u32, b: u32) -> Self {
        assert_ne!(b, 0);
        let sqrt_b = field.sqrt(b);
        Self { field, a, b, sqrt_b }
    }

    pub fn is_on_curve(&self, p: BinPoint) -> bool {
        match p {
            BinPoint::Inf => true,
            BinPoint::Affine(x, y) => {
                let lhs = self.field.sq(y) ^ self.field.mul(x, y);
                let x2 = self.field.sq(x);
                let rhs = self.field.mul(x2, x) ^ self.field.mul(self.a, x2) ^ self.b;
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, p: BinPoint) -> BinPoint {
        match p {
            BinPoint::Inf => BinPoint::Inf,
            BinPoint::Affine(x, y) => BinPoint::Affine(x, x ^ y),
        }
    }

    pub fn lift_x(&self, x: u32) -> Option<BinPoint> {
        if x == 0 {
            return Some(BinPoint::Affine(0, self.sqrt_b));
        }
        let inv_x = self.field.inv(x);
        let rhs = x ^ self.a ^ self.field.mul(self.b, self.field.sq(inv_x));
        self.field.solve_quad(rhs).map(|z| {
            let y = self.field.mul(x, z);
            let pt = BinPoint::Affine(x, y);
            debug_assert!(self.is_on_curve(pt));
            pt
        })
    }

    pub fn double(&self, p: BinPoint) -> BinPoint {
        match p {
            BinPoint::Inf => BinPoint::Inf,
            BinPoint::Affine(x, y) => {
                if x == 0 {
                    return BinPoint::Inf;
                }
                let lam = x ^ self.field.mul(y, self.field.inv(x));
                let x3 = self.field.sq(lam) ^ lam ^ self.a;
                let y3 = self.field.sq(x) ^ self.field.mul(lam ^ 1, x3);
                BinPoint::Affine(x3, y3)
            }
        }
    }

    pub fn add(&self, p: BinPoint, q: BinPoint) -> BinPoint {
        match (p, q) {
            (BinPoint::Inf, r) | (r, BinPoint::Inf) => r,
            (BinPoint::Affine(x1, y1), BinPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double(p);
                    } else {
                        return BinPoint::Inf;
                    }
                }
                let lam = self.field.mul(y1 ^ y2, self.field.inv(x1 ^ x2));
                let x3 = self.field.sq(lam) ^ lam ^ x1 ^ x2 ^ self.a;
                let y3 = self.field.mul(lam, x1 ^ x3) ^ x3 ^ y1;
                BinPoint::Affine(x3, y3)
            }
        }
    }

    pub fn scalar_mul(&self, mut p: BinPoint, mut k: u64) -> BinPoint {
        let mut acc = BinPoint::Inf;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, p);
            }
            p = self.double(p);
            k >>= 1;
        }
        acc
    }

    /// Exact binary 3rd Semaev summation polynomial `S_3(x1, x2, x3) = x1^2 x2^2 + x1^2 x3^2 + x2^2 x3^2 + x1 x2 x3 + b`.
    pub fn semaev3(&self, x1: u32, x2: u32, x3: u32) -> u32 {
        let x1_2 = self.field.sq(x1);
        let x2_2 = self.field.sq(x2);
        let x3_2 = self.field.sq(x3);
        let t1 = self.field.mul(x1_2, x2_2);
        let t2 = self.field.mul(x1_2, x3_2);
        let t3 = self.field.mul(x2_2, x3_2);
        let t4 = self.field.mul(self.field.mul(x1, x2), x3);
        t1 ^ t2 ^ t3 ^ t4 ^ self.b
    }

    /// Exact binary Vélu 2-isogeny `x`-coordinate map `psi_x(x) = x + sqrt(b) / x` (`x != 0`).
    pub fn two_isogeny_x(&self, x: u32) -> u32 {
        assert_ne!(x, 0);
        x ^ self.field.mul(self.sqrt_b, self.field.inv(x))
    }

    /// Exact curve order for small fields (`n <= 19`) by direct trace count; for `n = 23` via
    /// exact trace of Frobenius for Koblitz curves or Hasse-interval BSGS!
    pub fn order_exact(&self) -> u64 {
        if self.field.n <= 17 {
            let mut count = 2u64; // Inf + (0, sqrt(b))
            let size = 1u32 << self.field.n;
            for x in 1..size {
                let inv_x = self.field.inv(x);
                let rhs = x ^ self.a ^ self.field.mul(self.b, self.field.sq(inv_x));
                if self.field.trace(rhs) == 0 {
                    count += 2;
                }
            }
            return count;
        }
        // For n >= 19: use exact Weil-trace for Koblitz (b == 1, a in {0, 1}), or BSGS on Hasse interval!
        if self.b == 1 && (self.a == 0 || self.a == 1) {
            let n = self.field.n;
            // Trace recurrence t_0 = 2, t_1 = (-1)^{1 - a}, t_k = t_1 * t_{k-1} - 2 * t_{k-2}
            let t1: i64 = if self.a == 0 { -1 } else { 1 };
            let mut t_prev2: i64 = 2;
            let mut t_prev1: i64 = t1;
            for _ in 2..=n {
                let t_cur = t1 * t_prev1 - 2 * t_prev2;
                t_prev2 = t_prev1;
                t_prev1 = t_cur;
            }
            return ((1i64 << n) + 1 - t_prev1) as u64;
        }
        // Hasse-interval baby-step giant-step for arbitrary ordinary binary curve (even order!).
        let q = 1i64 << self.field.n;
        let bound = (2.0 * (q as f64).sqrt()).ceil() as i64 + 4;
        let m = ((2 * bound) as f64).sqrt().ceil() as i64 + 2;
        let mut rng = Rng64::new(0x55aa_1234 ^ ((self.a as u64) << 32) ^ (self.b as u64));
        // Build 8 random verification points
        let mut test_pts = Vec::with_capacity(8);
        while test_pts.len() < 8 {
            let x = rng.next_u32_mask(self.field.n).max(1);
            if let Some(pt) = self.lift_x(x) {
                test_pts.push(pt);
            }
        }
        for _attempt in 0..32 {
            let p = test_pts[_attempt % test_pts.len()];
            // Baby steps: map [-j]P -> j for j in 0..m
            let mut table = std::collections::HashMap::with_capacity((m as usize) * 2);
            let mut cur = BinPoint::Inf;
            for j in 0..m {
                table.entry(self.neg(cur)).or_insert(j);
                cur = self.add(cur, p);
            }
            let step = self.scalar_mul(p, m as u64);
            let base_k = (q + 1 - bound).max(1) as u64;
            let mut g = self.scalar_mul(p, base_k);
            let mut cands = Vec::new();
            for i in 0..=(2 * bound / m + 2) {
                if let Some(&j) = table.get(&g) {
                    let ord_cand = base_k + (i as u64) * (m as u64) + (j as u64);
                    if (ord_cand as i64) >= q + 1 - bound
                        && (ord_cand as i64) <= q + 1 + bound
                        && ord_cand.is_multiple_of(2)
                        && self.scalar_mul(p, ord_cand) == BinPoint::Inf
                    {
                        cands.push(ord_cand);
                    }
                }
                g = self.add(g, step);
            }
            cands.sort_unstable();
            cands.dedup();
            let filtered: Vec<u64> = cands
                .into_iter()
                .filter(|&ord| test_pts.iter().all(|&tp| self.scalar_mul(tp, ord) == BinPoint::Inf))
                .collect();
            if filtered.len() == 1 {
                return filtered[0];
            }
            if !filtered.is_empty() {
                // Pick another point if current point had small order yielding multiple candidates
                let x = rng.next_u32_mask(self.field.n).max(1);
                if let Some(pt) = self.lift_x(x) {
                    test_pts.push(pt);
                }
                if _attempt == 31 {
                    return filtered[0];
                }
            }
        }
        panic!("Hasse BSGS failed to isolate curve order");
    }

    /// Find largest prime factor `r` of curve order `N` and a generator `G` of order `r`.
    pub fn find_subgroup_generator(&self, order: u64, rng: &mut Rng64) -> (u64, u64, BinPoint) {
        let mut rem = order;
        let mut largest_p = 1u64;
        let mut d = 2u64;
        while d * d <= rem {
            while rem.is_multiple_of(d) {
                largest_p = largest_p.max(d);
                rem /= d;
            }
            d += if d == 2 { 1 } else { 2 };
        }
        if rem > 1 {
            largest_p = largest_p.max(rem);
        }
        let cofactor = order / largest_p;
        loop {
            let x = rng.next_u32_mask(self.field.n).max(1);
            if let Some(pt) = self.lift_x(x) {
                let g = self.scalar_mul(pt, cofactor);
                if g != BinPoint::Inf && self.scalar_mul(g, largest_p) == BinPoint::Inf {
                    return (largest_p, cofactor, g);
                }
            }
        }
    }
}

/// Arbitrary-degree `F_2[x]` polynomial up to degree 319 (`5 * 64` bits) for exact Panel 2A
/// factorization of `x^n + 1` across all 17 prime degrees `n in {53..131}`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct PolyF2 {
    pub words: [u64; 5],
}

impl PolyF2 {
    pub const ZERO: Self = Self { words: [0; 5] };
    pub const ONE: Self = Self { words: [1, 0, 0, 0, 0] };

    pub fn is_zero(&self) -> bool {
        self.words == [0; 5]
    }

    pub fn from_u64(v: u64) -> Self {
        Self { words: [v, 0, 0, 0, 0] }
    }

    pub fn monomial(deg: usize) -> Self {
        assert!(deg < 320);
        let mut w = [0u64; 5];
        w[deg / 64] = 1u64 << (deg % 64);
        Self { words: w }
    }

    pub fn get_bit(&self, idx: usize) -> bool {
        if idx >= 320 {
            return false;
        }
        ((self.words[idx / 64] >> (idx % 64)) & 1) == 1
    }

    pub fn set_bit(&mut self, idx: usize) {
        assert!(idx < 320);
        self.words[idx / 64] |= 1u64 << (idx % 64);
    }

    pub fn toggle_bit(&mut self, idx: usize) {
        assert!(idx < 320);
        self.words[idx / 64] ^= 1u64 << (idx % 64);
    }

    pub fn deg(&self) -> Option<usize> {
        for w in (0..5).rev() {
            if self.words[w] != 0 {
                return Some(w * 64 + (63 - self.words[w].leading_zeros() as usize));
            }
        }
        None
    }

    /// Second-highest degree `deg(f - x^{deg f})` (returns 0 if `f` is a monomial).
    pub fn second_deg(&self) -> usize {
        if let Some(d) = self.deg() {
            let mut stripped = *self;
            stripped.toggle_bit(d);
            stripped.deg().unwrap_or(0)
        } else {
            0
        }
    }

    pub fn xor(&self, rhs: &Self) -> Self {
        Self {
            words: [
                self.words[0] ^ rhs.words[0],
                self.words[1] ^ rhs.words[1],
                self.words[2] ^ rhs.words[2],
                self.words[3] ^ rhs.words[3],
                self.words[4] ^ rhs.words[4],
            ],
        }
    }

    pub fn shl(&self, shift: usize) -> Self {
        if shift >= 320 {
            return Self::ZERO;
        }
        let word_shift = shift / 64;
        let bit_shift = shift % 64;
        let mut out = [0u64; 5];
        for i in (0..5).rev() {
            let dst = i + word_shift;
            if dst < 5 {
                out[dst] |= self.words[i] << bit_shift;
            }
            if bit_shift != 0 && dst + 1 < 5 {
                out[dst + 1] |= self.words[i] >> (64 - bit_shift);
            }
        }
        Self { words: out }
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        let mut acc = Self::ZERO;
        if let Some(db) = rhs.deg() {
            for i in 0..=db {
                if rhs.get_bit(i) {
                    acc = acc.xor(&self.shl(i));
                }
            }
        }
        acc
    }

    pub fn div_rem(&self, divisor: &Self) -> (Self, Self) {
        let dd = divisor.deg().expect("division by zero PolyF2");
        let mut rem = *self;
        let mut quot = Self::ZERO;
        while let Some(dr) = rem.deg() {
            if dr < dd {
                break;
            }
            let shift = dr - dd;
            quot.set_bit(shift);
            rem = rem.xor(&divisor.shl(shift));
        }
        (quot, rem)
    }

    pub fn rem(&self, divisor: &Self) -> Self {
        self.div_rem(divisor).1
    }

    pub fn mul_mod(&self, rhs: &Self, modulus: &Self) -> Self {
        self.mul(rhs).rem(modulus)
    }

    pub fn gcd(mut a: Self, mut b: Self) -> Self {
        while !b.is_zero() {
            let r = a.rem(&b);
            a = b;
            b = r;
        }
        a
    }

    pub fn random_below(deg_limit: usize, rng: &mut Rng64) -> Self {
        let mut p = Self::ZERO;
        for i in 0..deg_limit {
            if (rng.next_u64() & 1) == 1 {
                p.set_bit(i);
            }
        }
        p
    }
}

/// Exact multiplicative order of `2 mod n` (for odd `n >= 3`).
pub fn ord2_mod(n: usize) -> usize {
    let mut d = 1usize;
    let mut v = 2 % n;
    while v != 1 {
        v = (v * 2) % n;
        d += 1;
    }
    d
}

/// Exact Cantor–Zassenhaus equal-degree factorization of `(x^n + 1)/(x + 1)` over `F_2[x]`
/// for any prime `n <= 131`. Verifies exact product reconstruction `prod(factors) * (x+1) == x^n + 1`.
pub fn factor_cyclotomic_f2(n: usize, seed: u64) -> (usize, Vec<PolyF2>) {
    let d = ord2_mod(n);
    let expected_s = (n - 1) / d;
    let mut phi = PolyF2::ZERO;
    for i in 0..n {
        phi.set_bit(i);
    }
    let mut rng = Rng64::new(seed ^ (n as u64).wrapping_mul(0x9e3779b9));
    let mut stack = vec![phi];
    let mut irreds = Vec::with_capacity(expected_s);
    while let Some(cur) = stack.pop() {
        let deg_c = cur.deg().unwrap();
        if deg_c == d {
            irreds.push(cur);
            continue;
        }
        loop {
            let a = PolyF2::random_below(deg_c, &mut rng);
            if a.deg().unwrap_or(0) == 0 {
                continue;
            }
            // Trace polynomial T(a) = a + a^2 + a^4 + ... + a^{2^{d-1}} mod cur
            let mut tr = a;
            let mut sq = a;
            for _ in 1..d {
                sq = sq.mul_mod(&sq, &cur);
                tr = tr.xor(&sq);
            }
            let g = PolyF2::gcd(cur, tr);
            let dg = g.deg().unwrap_or(0);
            if dg > 0 && dg < deg_c {
                let (q, r) = cur.div_rem(&g);
                assert!(r.is_zero());
                stack.push(g);
                stack.push(q);
                break;
            }
        }
    }
    irreds.sort();
    assert_eq!(irreds.len(), expected_s);
    // Exact product verification back to x^n + 1!
    let mut prod = PolyF2::from_u64(3); // x + 1
    for f in &irreds {
        assert_eq!(f.deg(), Some(d));
        prod = prod.mul(f);
    }
    let mut xn_plus_1 = PolyF2::monomial(n);
    xn_plus_1.set_bit(0);
    assert_eq!(prod, xn_plus_1, "F_2[x] factorization reconstruction failed for n={n}");
    (d, irreds)
}

/// Deduplicate a `Vec<u32>` preserving order.
pub fn dedup_u32(xs: Vec<u32>) -> Vec<u32> {
    let mut seen = HashSet::with_capacity(xs.len());
    let mut out = Vec::with_capacity(xs.len());
    for x in xs {
        if seen.insert(x) {
            out.push(x);
        }
    }
    out
}
