#![forbid(unsafe_code)]

use std::collections::HashMap;

/// Deterministic SplitMix64 PRNG (zero external dependencies).
#[derive(Clone, Debug)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        // Rejection sampling to avoid modulo bias.
        let threshold = (u64::MAX - bound + 1) % bound;
        loop {
            let x = self.next_u64();
            if x >= threshold {
                return x % bound;
            }
        }
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        let n = slice.len();
        if n <= 1 {
            return;
        }
        for i in (1..n).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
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

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5u64;
    while d.saturating_mul(d) <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

pub fn prime_factors(mut n: u64) -> Vec<u64> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d.saturating_mul(d) <= n {
        if n.is_multiple_of(d) {
            out.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.push(n);
    }
    out
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = fp_mul(res, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn fp_inv(a: u64, p: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(p));
    fp_pow(a, p - 2, p)
}

pub fn primitive_root(p: u64) -> u64 {
    let phi = p - 1;
    let factors = prime_factors(phi);
    for g in 2..p {
        if factors.iter().all(|&q| fp_pow(g, phi / q, p) != 1) {
            return g;
        }
    }
    unreachable!("prime p always has a primitive root");
}

/// Precomputed discrete-log table and Legendre table for F_p (p <= 200,000).
pub struct PrimeFieldCtx {
    pub p: u64,
    pub prim_root: u64,
    pub dlog: Vec<u32>,
    pub legendre: Vec<i8>,
}

impl PrimeFieldCtx {
    pub fn new(p: u64) -> Self {
        let g = primitive_root(p);
        let mut dlog = vec![0u32; p as usize];
        let mut cur = 1u64;
        for e in 0..(p - 1) {
            dlog[cur as usize] = e as u32;
            cur = fp_mul(cur, g, p);
        }
        let mut legendre = vec![-1i8; p as usize];
        legendre[0] = 0;
        for x in 1..p {
            let sq = fp_mul(x, x, p);
            legendre[sq as usize] = 1;
        }
        Self {
            p,
            prim_root: g,
            dlog,
            legendre,
        }
    }

    /// Residue character `chi_k(z) in {0, ..., k - 1}`.
    /// For `z == 0`, returns `0`.
    /// When `k | (p - 1)`, `dlog[z] % k` is identically the algebraic `k`-th power
    /// residue character `z^((p-1)/k) = (g^((p-1)/k))^(chi_k(z))`.
    /// When `k` does not divide `p - 1`, `dlog[z] % k` generalizes it uniformly.
    #[inline]
    pub fn chi_k(&self, z: u64, k: usize) -> usize {
        if z == 0 {
            0
        } else {
            (self.dlog[z as usize] as usize) % k
        }
    }

    /// Exact square root in F_p (returns `None` if non-residue).
    pub fn sqrt(&self, z: u64) -> Option<u64> {
        if z == 0 {
            return Some(0);
        }
        if self.legendre[z as usize] != 1 {
            return None;
        }
        let e = self.dlog[z as usize] as u64;
        debug_assert!(e.is_multiple_of(2));
        Some(fp_pow(self.prim_root, e / 2, self.p))
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

/// Short Weierstrass curve `y^2 = x^3 + a*x + b (mod p)`.
#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn is_nonsingular(&self) -> bool {
        let a3 = fp_mul(fp_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = fp_mul(self.b, self.b, self.p);
        let disc = fp_add(fp_mul(4, a3, self.p), fp_mul(27, b2, self.p), self.p);
        disc != 0
    }

    pub fn j_invariant(&self) -> u64 {
        let a3 = fp_mul(fp_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = fp_mul(self.b, self.b, self.p);
        let num = fp_mul(1728 % self.p, fp_mul(4, a3, self.p), self.p);
        let den = fp_add(fp_mul(4, a3, self.p), fp_mul(27, b2, self.p), self.p);
        fp_mul(num, fp_inv(den, self.p), self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                let lhs = fp_mul(y, y, self.p);
                let rhs = self.rhs(x);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = fp_mul(x, x, self.p);
        let x3 = fp_mul(x2, x, self.p);
        let ax = fp_mul(self.a, x, self.p);
        fp_add(fp_add(x3, ax, self.p), self.b, self.p)
    }

    pub fn order(&self, ctx: &PrimeFieldCtx) -> u64 {
        debug_assert_eq!(self.p, ctx.p);
        let mut count = 1i64; // point at infinity
        for x in 0..self.p {
            let y2 = self.rhs(x);
            count += 1 + i64::from(ctx.legendre[y2 as usize]);
        }
        count as u64
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (p, Point::Infinity) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if fp_add(y1, y2, self.p) == 0 {
                        return Point::Infinity;
                    }
                    // Point doubling
                    let num = fp_add(
                        fp_mul(3, fp_mul(x1, x1, self.p), self.p),
                        self.a,
                        self.p,
                    );
                    let den = fp_mul(2, y1, self.p);
                    let lam = fp_mul(num, fp_inv(den, self.p), self.p);
                    let x3 = fp_sub(fp_mul(lam, lam, self.p), fp_mul(2, x1, self.p), self.p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, self.p);
                    let den = fp_sub(x2, x1, self.p);
                    let lam = fp_mul(num, fp_inv(den, self.p), self.p);
                    let x3 = fp_sub(
                        fp_sub(fp_mul(lam, lam, self.p), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut n: u64, mut base: Point) -> Point {
        let mut acc = Point::Infinity;
        while n > 0 {
            if n & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            n >>= 1;
        }
        acc
    }

    /// Evaluate the `k`-division polynomial `psi_k` at affine point `(x, y)` for `k in {2, 3, 5, 7}`.
    pub fn psi_k(&self, k: usize, x: u64, y: u64) -> u64 {
        let p = self.p;
        let a = self.a;
        let b = self.b;
        let mul = |u, v| fp_mul(u, v, p);
        let add = |u, v| fp_add(u, v, p);
        let sub = |u, v| fp_sub(u, v, p);

        match k {
            2 => mul(2, y),
            3 => {
                // psi_3 = 3x^4 + 6Ax^2 + 12Bx - A^2
                let x2 = mul(x, x);
                let x4 = mul(x2, x2);
                let t1 = mul(3, x4);
                let t2 = mul(6, mul(a, x2));
                let t3 = mul(12, mul(b, x));
                let t4 = mul(a, a);
                sub(add(add(t1, t2), t3), t4)
            }
            5 | 7 => {
                let x2 = mul(x, x);
                let x3 = mul(x2, x);
                let x4 = mul(x2, x2);
                let x6 = mul(x4, x2);
                let a2 = mul(a, a);
                let a3 = mul(a2, a);
                let b2 = mul(b, b);
                let f = add(add(x3, mul(a, x)), b);
                let f2 = mul(f, f);

                let psi3 = {
                    let t1 = mul(3, x4);
                    let t2 = mul(6, mul(a, x2));
                    let t3 = mul(12, mul(b, x));
                    sub(add(add(t1, t2), t3), a2)
                };
                let psi3_3 = mul(mul(psi3, psi3), psi3);

                // P4(x) = psi_4 / (2y) = 2*(x^6 + 5Ax^4 + 20Bx^3 - 5A^2x^2 - 4ABx - 8B^2 - A^3)
                let inner = sub(
                    sub(
                        sub(
                            sub(
                                add(add(x6, mul(5, mul(a, x4))), mul(20, mul(b, x3))),
                                mul(5, mul(a2, x2)),
                            ),
                            mul(4, mul(mul(a, b), x)),
                        ),
                        mul(8, b2),
                    ),
                    a3,
                );
                let p4 = mul(2, inner);

                // (2y)^4 = 16 * f(x)^2
                let y2_4 = mul(16, f2);
                // psi_5 = (2y)^4 * P4 - psi_3^3
                let psi5 = sub(mul(y2_4, p4), psi3_3);
                if k == 5 {
                    psi5
                } else {
                    // psi_7 = psi_5 * psi_3^3 - (2y)^4 * P4^3
                    let p4_3 = mul(mul(p4, p4), p4);
                    sub(mul(psi5, psi3_3), mul(y2_4, p4_3))
                }
            }
            _ => panic!("unsupported k = {k}"),
        }
    }

    /// Evaluate the line through `p1` and `p2` (tangent if `p1 == p2`) at `q`.
    pub fn eval_line(&self, p1: Point, p2: Point, q: Point) -> u64 {
        let (x1, y1) = match p1 {
            Point::Affine(x, y) => (x, y),
            Point::Infinity => return 1,
        };
        let (x2, y2) = match p2 {
            Point::Affine(x, y) => (x, y),
            Point::Infinity => return 1,
        };
        let (xq, yq) = match q {
            Point::Affine(x, y) => (x, y),
            Point::Infinity => return 1,
        };
        if x1 == x2 {
            if fp_add(y1, y2, self.p) == 0 {
                // Vertical line x - x1
                return fp_sub(xq, x1, self.p);
            }
            // Tangent line at (x1, y1)
            let num = fp_add(
                fp_mul(3, fp_mul(x1, x1, self.p), self.p),
                self.a,
                self.p,
            );
            let den = fp_mul(2, y1, self.p);
            let lam = fp_mul(num, fp_inv(den, self.p), self.p);
            let dx = fp_sub(xq, x1, self.p);
            let dy = fp_sub(yq, y1, self.p);
            fp_sub(dy, fp_mul(lam, dx, self.p), self.p)
        } else {
            let num = fp_sub(y2, y1, self.p);
            let den = fp_sub(x2, x1, self.p);
            let lam = fp_mul(num, fp_inv(den, self.p), self.p);
            let dx = fp_sub(xq, x1, self.p);
            let dy = fp_sub(yq, y1, self.p);
            fp_sub(dy, fp_mul(lam, dx, self.p), self.p)
        }
    }

    /// Exact algebraic Miller function `f_{k, T}(P)` for rational `k`-torsion point `T`
    /// (`k in {2, 3, 5}`). Returns `None` if `P` hits a zero or pole of `f_{k, T}`.
    pub fn miller_fn(&self, k: usize, t: Point, q: Point) -> Option<u64> {
        let (xt, _) = match t {
            Point::Affine(x, y) => (x, y),
            Point::Infinity => return None,
        };
        let (xq, _) = match q {
            Point::Affine(x, y) => (x, y),
            Point::Infinity => return None,
        };
        match k {
            2 => {
                // f_{2, T}(Q) = x(Q) - x(T)
                let v = fp_sub(xq, xt, self.p);
                if v == 0 { None } else { Some(v) }
            }
            3 => {
                // f_{3, T}(Q) = L_{T, T}(Q) (tangent at 3-torsion point T has div = 3(T) - 3(O))
                let v = self.eval_line(t, t, q);
                if v == 0 { None } else { Some(v) }
            }
            5 => {
                // Double-and-add Miller loop for k = 5 = 0b101:
                // Step 1: R = T -> 2T: f1 = L_{T,T}(Q) / (x_Q - x_{2T})
                // Step 2: 2T -> 4T: f2 = f1^2 * L_{2T,2T}(Q) / (x_Q - x_{4T})
                // Step 3: 4T + T = O: f3 = f2 * (x_Q - x_T)  (since 4T = -T, x_{4T} = x_T,
                //         so (x_Q - x_{4T}) cancels with (x_Q - x_T)!)
                // Thus f_{5, T}(Q) = (L_{T,T}(Q) / (x_Q - x_{2T}))^2 * L_{2T,2T}(Q)
                // when x_Q != x_T and x_Q != x_{2T}.
                let t2 = self.add(t, t);
                let (x2t, _) = match t2 {
                    Point::Affine(x, y) => (x, y),
                    Point::Infinity => return None,
                };
                if xq == xt || xq == x2t {
                    return None;
                }
                let l1 = self.eval_line(t, t, q);
                let l2 = self.eval_line(t2, t2, q);
                let v2 = fp_sub(xq, x2t, self.p);
                if l1 == 0 || l2 == 0 || v2 == 0 {
                    return None;
                }
                let ratio = fp_mul(l1, fp_inv(v2, self.p), self.p);
                let ratio2 = fp_mul(ratio, ratio, self.p);
                Some(fp_mul(ratio2, l2, self.p))
            }
            _ => None,
        }
    }

    /// Find a point of exact order `target_order` (returns first deterministic affine point).
    pub fn find_generator(&self, ctx: &PrimeFieldCtx, group_order: u64) -> Point {
        let factors = prime_factors(group_order);
        for x in 1..self.p {
            let y2 = self.rhs(x);
            if let Some(y) = ctx.sqrt(y2) {
                if y == 0 {
                    continue;
                }
                let pt = Point::Affine(x, y);
                if self.mul(group_order, pt) == Point::Infinity
                    && factors
                        .iter()
                        .all(|&q| self.mul(group_order / q, pt) != Point::Infinity)
                {
                    return pt;
                }
            }
        }
        // Fallback: find point of maximal order (for non-cyclic curves, return largest cyclic order)
        panic!("no cyclic generator found");
    }

    /// Find any affine point of exact order `k` (when `k | #E(F_p)`).
    pub fn find_torsion_point(&self, ctx: &PrimeFieldCtx, group_order: u64, k: u64) -> Option<Point> {
        if !group_order.is_multiple_of(k) {
            return None;
        }
        let cofactor = group_order / k;
        for x in 0..self.p {
            let y2 = self.rhs(x);
            if let Some(y) = ctx.sqrt(y2) {
                let pt = Point::Affine(x, y);
                let cand = self.mul(cofactor, pt);
                if cand != Point::Infinity && self.mul(k, cand) == Point::Infinity {
                    return Some(cand);
                }
            }
        }
        None
    }

    /// Find an affine point `G` whose order is divisible by `k` (and as large as possible).
    pub fn find_point_with_order_divisible_by(
        &self,
        ctx: &PrimeFieldCtx,
        group_order: u64,
        k: u64,
    ) -> Option<(Point, u64)> {
        let factors = prime_factors(group_order);
        let mut best: Option<(Point, u64)> = None;
        for x in 1..self.p {
            let y2 = self.rhs(x);
            if let Some(y) = ctx.sqrt(y2) {
                if y == 0 {
                    continue;
                }
                let pt = Point::Affine(x, y);
                // Compute exact order of pt
                let mut ord = group_order;
                for &q in &factors {
                    while ord.is_multiple_of(q) && self.mul(ord / q, pt) == Point::Infinity {
                        ord /= q;
                    }
                }
                if ord.is_multiple_of(k)
                    && ord >= 500
                    && best.is_none_or(|(_, best_ord)| ord > best_ord)
                {
                    best = Some((pt, ord));
                    if ord == group_order {
                        return best;
                    }
                }
            }
        }
        best
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SelectorKind {
    ChiX,
    ChiY,
    ChiPsiK,
    ChiXMinusC,
}

impl SelectorKind {
    pub const ALL: [SelectorKind; 4] = [
        SelectorKind::ChiX,
        SelectorKind::ChiY,
        SelectorKind::ChiPsiK,
        SelectorKind::ChiXMinusC,
    ];

    pub fn name(self) -> &'static str {
        match self {
            SelectorKind::ChiX => "chi_k_x",
            SelectorKind::ChiY => "chi_k_y",
            SelectorKind::ChiPsiK => "chi_k_psi_k",
            SelectorKind::ChiXMinusC => "chi_k_x_minus_c",
        }
    }

    pub fn eval(
        self,
        curve: &Curve,
        ctx: &PrimeFieldCtx,
        k: usize,
        shift_c: u64,
        pt: Point,
    ) -> usize {
        let (x, y) = match pt {
            Point::Affine(x, y) => (x, y),
            Point::Infinity => return 0,
        };
        let val = match self {
            SelectorKind::ChiX => x,
            SelectorKind::ChiY => y,
            SelectorKind::ChiPsiK => curve.psi_k(k, x, y),
            SelectorKind::ChiXMinusC => fp_sub(x, shift_c, curve.p),
        };
        ctx.chi_k(val, k)
    }
}

/// Mutual information `I(S; L)` in bits for two discrete arrays taking values in `0..k`.
pub fn mutual_information_bits(s: &[usize], l: &[usize], k: usize) -> f64 {
    let n = s.len();
    debug_assert_eq!(n, l.len());
    if n == 0 {
        return 0.0;
    }
    let mut joint = vec![0usize; k * k];
    let mut marg_s = vec![0usize; k];
    let mut marg_l = vec![0usize; k];
    for (&sv, &lv) in s.iter().zip(l.iter()) {
        joint[sv * k + lv] += 1;
        marg_s[sv] += 1;
        marg_l[lv] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0f64;
    for sv in 0..k {
        if marg_s[sv] == 0 {
            continue;
        }
        let ps = (marg_s[sv] as f64) / nf;
        for lv in 0..k {
            let c = joint[sv * k + lv];
            if c == 0 {
                continue;
            }
            let pl = (marg_l[lv] as f64) / nf;
            let psl = (c as f64) / nf;
            mi += psl * (psl / (ps * pl)).log2();
        }
    }
    mi.max(0.0)
}

/// Shannon entropy `H(S)` in bits for discrete values in `0..k`.
pub fn entropy_bits(s: &[usize], k: usize) -> f64 {
    let n = s.len();
    if n == 0 {
        return 0.0;
    }
    let mut counts = vec![0usize; k];
    for &v in s {
        counts[v] += 1;
    }
    let nf = n as f64;
    let mut h = 0.0f64;
    for c in counts {
        if c > 0 {
            let p = (c as f64) / nf;
            h -= p * p.log2();
        }
    }
    h
}

#[derive(Clone, Debug)]
pub struct PermNullStats {
    pub mi_bits: f64,
    pub null_mean: f64,
    pub null_p95: f64,
    pub null_p99: f64,
    pub p_value: f64,
}

pub fn mi_with_permutation_null(
    s: &[usize],
    l: &[usize],
    k: usize,
    trials: usize,
    rng: &mut Rng64,
) -> PermNullStats {
    let obs = mutual_information_bits(s, l, k);
    let mut perm_l = l.to_vec();
    let mut null_vals = Vec::with_capacity(trials);
    let mut ge_count = 0usize;
    for _ in 0..trials {
        rng.shuffle(&mut perm_l);
        let v = mutual_information_bits(s, &perm_l, k);
        if v >= obs {
            ge_count += 1;
        }
        null_vals.push(v);
    }
    null_vals.sort_by(|a, b| a.total_cmp(b));
    let null_mean = null_vals.iter().sum::<f64>() / (trials as f64);
    let idx95 = ((trials * 95) / 100).min(trials.saturating_sub(1));
    let idx99 = ((trials * 99) / 100).min(trials.saturating_sub(1));
    let p_value = ((ge_count + 1) as f64) / ((trials + 1) as f64);
    PermNullStats {
        mi_bits: obs,
        null_mean,
        null_p95: null_vals[idx95],
        null_p99: null_vals[idx99],
        p_value,
    }
}

/// Curve descriptor discovered by deterministic scan.
#[derive(Clone, Debug)]
pub struct PrimeOrderCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub j_inv: u64,
    pub gen: Point,
    pub panel: &'static str,
}

pub fn select_prime_order_curves(
    ctx: &PrimeFieldCtx,
    count: usize,
    panel: &'static str,
) -> Vec<PrimeOrderCurve> {
    let mut found = Vec::with_capacity(count);
    let a = 3u64;
    let mut b = 1u64;
    while found.len() < count && b < ctx.p {
        let curve = Curve { p: ctx.p, a, b };
        if curve.is_nonsingular() {
            let j = curve.j_invariant();
            if j != 0 && j != (1728 % ctx.p) {
                let ord = curve.order(ctx);
                if ord != ctx.p && is_prime_u64(ord) && gcd_u64(ord, 210) == 1 {
                    let gen = curve.find_generator(ctx, ord);
                    found.push(PrimeOrderCurve {
                        p: ctx.p,
                        a,
                        b,
                        order: ord,
                        j_inv: j,
                        gen,
                        panel,
                    });
                }
            }
        }
        b += 1;
    }
    assert_eq!(found.len(), count, "failed to find enough prime-order curves");
    found
}

#[derive(Clone, Debug)]
pub struct PlantedControlCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub k: usize,
    pub group_order: u64,
    pub subgroup_order: u64,
    pub torsion_pt: Point,
    pub gen: Point,
}

/// Deterministically scan `y^2 = x^3 + 3x + b (mod p)` for an ordinary curve with
/// a rational `k`-torsion point `T` and a generator `G` (`k | ord(G)`) on which the
/// algebraic `k`-descent map `chi_k(f_{k, T}(P))` is nontrivial (`chi_k(f_{k, T}(G)) != 0`).
pub fn select_planted_control(ctx: &PrimeFieldCtx, k: usize) -> PlantedControlCurve {
    let a = 3u64;
    for b in 1..ctx.p {
        let curve = Curve { p: ctx.p, a, b };
        if !curve.is_nonsingular() {
            continue;
        }
        let j = curve.j_invariant();
        if j == 0 || j == (1728 % ctx.p) {
            continue;
        }
        let ord = curve.order(ctx);
        if ord == ctx.p || !ord.is_multiple_of(k as u64) {
            continue;
        }
        let Some(t_pt) = curve.find_torsion_point(ctx, ord, k as u64) else {
            continue;
        };
        let Some((gen, sub_ord)) = curve.find_point_with_order_divisible_by(ctx, ord, k as u64)
        else {
            continue;
        };
        if let Some(val) = curve.miller_fn(k, t_pt, gen) {
            let img = ctx.chi_k(val, k);
            if img != 0 && gcd_u64(img as u64, k as u64) == 1 {
                return PlantedControlCurve {
                    p: ctx.p,
                    a,
                    b,
                    k,
                    group_order: ord,
                    subgroup_order: sub_ord,
                    torsion_pt: t_pt,
                    gen,
                };
            }
        }
    }
    panic!("failed to find planted control curve for p={}, k={}", ctx.p, k);
}

#[derive(Clone, Debug)]
pub struct CellMeasurement {
    pub panel: String,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub k: usize,
    pub p_mod_k: u64,
    pub selector: String,
    pub hom_pairs: usize,
    pub hom_violations: usize,
    pub hom_violation_rate: f64,
    pub entropy_bits: f64,
    pub mi_bits: f64,
    pub mi_null_mean: f64,
    pub mi_null_p95: f64,
    pub mi_null_p99: f64,
    pub perm_p_value: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct MeasureConfig {
    pub shift_c: u64,
    pub hom_pairs: usize,
    pub mi_points: usize,
    pub perm_trials: usize,
}

/// Evaluate a single prime-order cell `(curve, k, selector)`.
pub fn measure_prime_order_cell(
    curve_info: &PrimeOrderCurve,
    ctx: &PrimeFieldCtx,
    k: usize,
    selector: SelectorKind,
    cfg: MeasureConfig,
    rng: &mut Rng64,
) -> CellMeasurement {
    let shift_c = cfg.shift_c;
    let hom_pairs = cfg.hom_pairs;
    let mi_points = cfg.mi_points;
    let perm_trials = cfg.perm_trials;
    let curve = Curve {
        p: curve_info.p,
        a: curve_info.a,
        b: curve_info.b,
    };
    let r = curve_info.order;

    // 1. Homomorphism violation test over `hom_pairs` random pairs `(P, Q)`.
    let mut violations = 0usize;
    let mut tested = 0usize;
    while tested < hom_pairs {
        let m1 = 1 + rng.gen_range(r - 1);
        let m2 = 1 + rng.gen_range(r - 1);
        let m3 = (m1 + m2) % r;
        if m3 == 0 {
            continue;
        }
        let p1 = curve.mul(m1, curve_info.gen);
        let p2 = curve.mul(m2, curve_info.gen);
        let p3 = curve.add(p1, p2);
        let s1 = selector.eval(&curve, ctx, k, shift_c, p1);
        let s2 = selector.eval(&curve, ctx, k, shift_c, p2);
        let s3 = selector.eval(&curve, ctx, k, shift_c, p3);
        if s3 != (s1 + s2) % k {
            violations += 1;
        }
        tested += 1;
    }

    // 2. Mutual information with `log_G(P) mod k` over `mi_points` seeded points.
    let mut s_vals = Vec::with_capacity(mi_points);
    let mut l_vals = Vec::with_capacity(mi_points);
    for _ in 0..mi_points {
        let m = 1 + rng.gen_range(r - 1);
        let pt = curve.mul(m, curve_info.gen);
        s_vals.push(selector.eval(&curve, ctx, k, shift_c, pt));
        l_vals.push((m % (k as u64)) as usize);
    }

    let ent = entropy_bits(&s_vals, k);
    let perm = mi_with_permutation_null(&s_vals, &l_vals, k, perm_trials, rng);

    CellMeasurement {
        panel: curve_info.panel.to_string(),
        p: curve_info.p,
        a: curve_info.a,
        b: curve_info.b,
        order: r,
        k,
        p_mod_k: curve_info.p % (k as u64),
        selector: selector.name().to_string(),
        hom_pairs,
        hom_violations: violations,
        hom_violation_rate: (violations as f64) / (hom_pairs as f64),
        entropy_bits: ent,
        mi_bits: perm.mi_bits,
        mi_null_mean: perm.null_mean,
        mi_null_p95: perm.null_p95,
        mi_null_p99: perm.null_p99,
        perm_p_value: perm.p_value,
    }
}

/// Evaluate a planted `k`-torsion control cell (`k | #E(F_p)`).
pub fn measure_planted_control_cell(
    ctrl: &PlantedControlCurve,
    ctx: &PrimeFieldCtx,
    hom_pairs: usize,
    mi_points: usize,
    perm_trials: usize,
    rng: &mut Rng64,
) -> CellMeasurement {
    let curve = Curve {
        p: ctrl.p,
        a: ctrl.a,
        b: ctrl.b,
    };
    let ord = ctrl.subgroup_order;
    let k = ctrl.k;

    let mut violations = 0usize;
    let mut tested = 0usize;
    while tested < hom_pairs {
        let m1 = 1 + rng.gen_range(ord - 1);
        let m2 = 1 + rng.gen_range(ord - 1);
        let m3 = (m1 + m2) % ord;
        if m3 == 0 {
            continue;
        }
        let p1 = curve.mul(m1, ctrl.gen);
        let p2 = curve.mul(m2, ctrl.gen);
        let p3 = curve.add(p1, p2);
        let (Some(v1), Some(v2), Some(v3)) = (
            curve.miller_fn(k, ctrl.torsion_pt, p1),
            curve.miller_fn(k, ctrl.torsion_pt, p2),
            curve.miller_fn(k, ctrl.torsion_pt, p3),
        ) else {
            continue;
        };
        let s1 = ctx.chi_k(v1, k);
        let s2 = ctx.chi_k(v2, k);
        let s3 = ctx.chi_k(v3, k);
        if s3 != (s1 + s2) % k {
            violations += 1;
        }
        tested += 1;
    }

    let mut s_vals = Vec::with_capacity(mi_points);
    let mut l_vals = Vec::with_capacity(mi_points);
    while s_vals.len() < mi_points {
        let m = 1 + rng.gen_range(ord - 1);
        let pt = curve.mul(m, ctrl.gen);
        if let Some(v) = curve.miller_fn(k, ctrl.torsion_pt, pt) {
            s_vals.push(ctx.chi_k(v, k));
            l_vals.push((m % (k as u64)) as usize);
        }
    }

    let ent = entropy_bits(&s_vals, k);
    let perm = mi_with_permutation_null(&s_vals, &l_vals, k, perm_trials, rng);

    let sel_name = match k {
        2 => "delta_2_x_minus_xT",
        3 => "delta_3_tangent_LT",
        5 => "delta_5_miller_f5T",
        _ => "delta_k_miller",
    };

    CellMeasurement {
        panel: "planted_control".to_string(),
        p: ctrl.p,
        a: ctrl.a,
        b: ctrl.b,
        order: ctrl.subgroup_order,
        k,
        p_mod_k: ctrl.p % (k as u64),
        selector: sel_name.to_string(),
        hom_pairs,
        hom_violations: violations,
        hom_violation_rate: (violations as f64) / (hom_pairs as f64),
        entropy_bits: ent,
        mi_bits: perm.mi_bits,
        mi_null_mean: perm.null_mean,
        mi_null_p95: perm.null_p95,
        mi_null_p99: perm.null_p99,
        perm_p_value: perm.p_value,
    }
}

/// Evaluate a uniform-random null selector on a prime-order curve (for Otto baseline & A/A).
pub fn measure_uniform_null_cell(
    curve_info: &PrimeOrderCurve,
    k: usize,
    hom_pairs: usize,
    mi_points: usize,
    rng: &mut Rng64,
) -> (usize, f64) {
    let r = curve_info.order;
    let mut table: HashMap<u64, usize> = HashMap::new();
    let mut get_label = |m: u64, rng: &mut Rng64| -> usize {
        *table.entry(m).or_insert_with(|| rng.gen_range(k as u64) as usize)
    };

    let mut violations = 0usize;
    let mut tested = 0usize;
    while tested < hom_pairs {
        let m1 = 1 + rng.gen_range(r - 1);
        let m2 = 1 + rng.gen_range(r - 1);
        let m3 = (m1 + m2) % r;
        if m3 == 0 {
            continue;
        }
        let s1 = get_label(m1, rng);
        let s2 = get_label(m2, rng);
        let s3 = get_label(m3, rng);
        if s3 != (s1 + s2) % k {
            violations += 1;
        }
        tested += 1;
    }

    let mut s_vals = Vec::with_capacity(mi_points);
    let mut l_vals = Vec::with_capacity(mi_points);
    for _ in 0..mi_points {
        let m = 1 + rng.gen_range(r - 1);
        s_vals.push(get_label(m, rng));
        l_vals.push((m % (k as u64)) as usize);
    }
    let mi = mutual_information_bits(&s_vals, &l_vals, k);
    (violations, mi)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chi_k_is_multiplicative_homomorphism_when_k_divides_p_minus_1() {
        let ctx = PrimeFieldCtx::new(100591); // 100170 = 2 * 3^3 * 5 * 7 * 53
        let mut rng = Rng64::new(42);
        for &k in &[2usize, 3, 5, 7] {
            assert_eq!((ctx.p - 1) % (k as u64), 0);
            for _ in 0..200 {
                let a = 1 + rng.gen_range(ctx.p - 1);
                let b = 1 + rng.gen_range(ctx.p - 1);
                let ab = fp_mul(a, b, ctx.p);
                assert_eq!(
                    ctx.chi_k(ab, k),
                    (ctx.chi_k(a, k) + ctx.chi_k(b, k)) % k,
                    "chi_{k} failed multiplicativity"
                );
                // Also verify against direct Euler power a^((p-1)/k)
                let root = fp_pow(ctx.prim_root, (ctx.p - 1) / (k as u64), ctx.p);
                let lhs = fp_pow(a, (ctx.p - 1) / (k as u64), ctx.p);
                let rhs = fp_pow(root, ctx.chi_k(a, k) as u64, ctx.p);
                assert_eq!(lhs, rhs);
            }
        }
    }

    #[test]
    fn division_polynomials_vanish_exactly_on_k_torsion() {
        let ctx = PrimeFieldCtx::new(100591);
        for &k in &[2usize, 3, 5, 7] {
            // Find an ordinary curve with rational k-torsion point
            let mut found = false;
            for b in 1..2000u64 {
                let curve = Curve { p: ctx.p, a: 3, b };
                if !curve.is_nonsingular() {
                    continue;
                }
                let ord = curve.order(&ctx);
                if !ord.is_multiple_of(k as u64) {
                    continue;
                }
                if let Some(Point::Affine(tx, ty)) = curve.find_torsion_point(&ctx, ord, k as u64) {
                    assert_eq!(curve.mul(k as u64, Point::Affine(tx, ty)), Point::Infinity);
                    assert_eq!(
                        curve.psi_k(k, tx, ty),
                        0,
                        "psi_{k} did not vanish on {k}-torsion point"
                    );
                    // Also check a non-k-torsion point has psi_k != 0
                    let mut checked_non = false;
                    for x in 1..200u64 {
                        if let Some(y) = ctx.sqrt(curve.rhs(x)) {
                            let pt = Point::Affine(x, y);
                            if curve.mul(k as u64, pt) != Point::Infinity {
                                assert_ne!(
                                    curve.psi_k(k, x, y),
                                    0,
                                    "psi_{k} vanished on non-{k}-torsion point"
                                );
                                checked_non = true;
                                break;
                            }
                        }
                    }
                    assert!(checked_non);
                    found = true;
                    break;
                }
            }
            assert!(found, "could not find curve with rational {k}-torsion");
        }
    }

    #[test]
    fn planted_k_descent_controls_have_zero_violations_and_full_mi() {
        let cases = [(100003u64, 2usize), (100003u64, 3usize), (131071u64, 5usize)];
        for (p, k) in cases {
            let ctx = PrimeFieldCtx::new(p);
            let ctrl = select_planted_control(&ctx, k);
            let mut rng = Rng64::new(12345 + (k as u64));
            let m = measure_planted_control_cell(&ctrl, &ctx, 1000, 1024, 50, &mut rng);
            assert_eq!(m.hom_violations, 0, "planted k={k} had violations!");
            let expected_mi = (k as f64).log2();
            assert!(
                (m.mi_bits - expected_mi).abs() < 0.05,
                "planted k={k} MI {} not near log2({k})={expected_mi}",
                m.mi_bits
            );
        }
    }

    #[test]
    fn prime_order_panel_curves_satisfy_protocol_invariants() {
        for &p in &[100003u64, 131071, 100591] {
            let ctx = PrimeFieldCtx::new(p);
            let n = if p == 100591 { 2 } else { 3 };
            let curves = select_prime_order_curves(&ctx, n, "test");
            assert_eq!(curves.len(), n);
            for c in curves {
                assert!(is_prime_u64(c.order));
                assert_ne!(c.order, c.p);
                assert_ne!(c.j_inv, 0);
                assert_ne!(c.j_inv, 1728 % c.p);
                assert_eq!(gcd_u64(c.order, 210), 1);
                let curve = Curve {
                    p: c.p,
                    a: c.a,
                    b: c.b,
                };
                assert!(curve.is_on_curve(c.gen));
                assert_eq!(curve.mul(c.order, c.gen), Point::Infinity);
            }
        }
    }
}
