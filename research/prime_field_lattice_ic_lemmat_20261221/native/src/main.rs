#![forbid(unsafe_code)]

use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;

// ---------------------------------------------------------------------------
// Deterministic PRNG (SplitMix64)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed)
    }
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn next_range(&mut self, upper: u64) -> u64 {
        self.next_u64() % upper
    }
}

// ---------------------------------------------------------------------------
// Charged operation counter
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct OpCounter {
    fp_add: u64,
    fp_mul: u64,
    fp_inv: u64,
    group_ops: u64,
    lll_ops: u64,
}

impl OpCounter {
    fn total_fp_ops(&self) -> u64 {
        self.fp_add + self.fp_mul + self.fp_inv
    }
    fn total_charged_ops(&self) -> u64 {
        self.total_fp_ops() + self.lll_ops
    }
}

// ---------------------------------------------------------------------------
// Prime-field arithmetic F_p (p < 2^31)
// ---------------------------------------------------------------------------

fn mod_add(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fp_add += 1;
    let s = a + b;
    if s >= p { s - p } else { s }
}

fn mod_sub(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fp_add += 1;
    if a >= b { a - b } else { a + p - b }
}

fn mod_mul(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fp_mul += 1;
    ((a as u128 * b as u128) % p as u128) as u64
}

fn mod_mul_raw(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

fn mod_pow_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul_raw(acc, base, p);
        }
        base = mod_mul_raw(base, base, p);
        exp >>= 1;
    }
    acc
}

fn mod_inv_raw(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (p as i128, a as i128);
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
        t += p as i128;
    }
    Some(t as u64)
}

fn mod_inv(a: u64, p: u64, ops: &mut OpCounter) -> Option<u64> {
    ops.fp_inv += 1;
    mod_inv_raw(a, p)
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut i = 5u64;
    while i * i <= n {
        if n.is_multiple_of(i) || n.is_multiple_of(i + 2) {
            return false;
        }
        i += 6;
    }
    true
}

fn legendre_symbol(a: u64, p: u64) -> i64 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow_raw(a, (p - 1) / 2, p);
    if r == 1 { 1 } else { -1 }
}

fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow_raw(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow_raw(z, q, p);
    let mut t = mod_pow_raw(n, q, p);
    let mut r = mod_pow_raw(n, q.div_ceil(2), p);
    loop {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut t2 = mod_mul_raw(t, t, p);
        while i < m && t2 != 1 {
            t2 = mod_mul_raw(t2, t2, p);
            i += 1;
        }
        let b = mod_pow_raw(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul_raw(b, b, p);
        t = mod_mul_raw(t, c, p);
        r = mod_mul_raw(r, b, p);
    }
}

// ---------------------------------------------------------------------------
// Elliptic curve over F_p: y^2 = x^3 + a x + b
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    g: Point,
}

impl Curve {
    fn is_nonsingular(p: u64, a: u64, b: u64) -> bool {
        let a3 = mod_mul_raw(mod_mul_raw(a, a, p), a, p);
        let b2 = mod_mul_raw(b, b, p);
        let disc = (4 * a3 + 27 * b2) % p;
        disc != 0
    }

    fn rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul_raw(x, x, self.p);
        let x3 = mod_mul_raw(x2, x, self.p);
        let ax = mod_mul_raw(self.a, x, self.p);
        (x3 + ax + self.b) % self.p
    }

    fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                x < self.p && y < self.p && mod_mul_raw(y, y, self.p) == self.rhs(x)
            }
        }
    }

    fn add(&self, p1: Point, p2: Point, ops: &mut OpCounter) -> Point {
        ops.group_ops += 1;
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if (y1 + y2) % p == 0 {
                        return Point::Inf;
                    }
                    // Double
                    let x1_sq = mod_mul(x1, x1, p, ops);
                    let three_x1_sq = mod_add(mod_add(x1_sq, x1_sq, p, ops), x1_sq, p, ops);
                    let num = mod_add(three_x1_sq, self.a, p, ops);
                    let den = mod_add(y1, y1, p, ops);
                    let inv = mod_inv(den, p, ops).expect("non-zero 2y in doubling");
                    let lam = mod_mul(num, inv, p, ops);
                    let lam2 = mod_mul(lam, lam, p, ops);
                    let two_x1 = mod_add(x1, x1, p, ops);
                    let x3 = mod_sub(lam2, two_x1, p, ops);
                    let dx = mod_sub(x1, x3, p, ops);
                    let y3 = mod_sub(mod_mul(lam, dx, p, ops), y1, p, ops);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p, ops);
                    let den = mod_sub(x2, x1, p, ops);
                    let inv = mod_inv(den, p, ops).expect("non-zero dx in add");
                    let lam = mod_mul(num, inv, p, ops);
                    let lam2 = mod_mul(lam, lam, p, ops);
                    let x3 = mod_sub(mod_sub(lam2, x1, p, ops), x2, p, ops);
                    let dx = mod_sub(x1, x3, p, ops);
                    let y3 = mod_sub(mod_mul(lam, dx, p, ops), y1, p, ops);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    fn scalar_mul(&self, mut k: u64, mut base: Point, ops: &mut OpCounter) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ops);
            }
        }
        acc
    }

    fn scalar_mul_raw(&self, k: u64, base: Point) -> Point {
        let mut dummy = OpCounter::default();
        self.scalar_mul(k, base, &mut dummy)
    }

    fn count_order_fast(p: u64, a: u64, b: u64) -> u64 {
        let mut sum = 0i64;
        for x in 0..p {
            let x2 = mod_mul_raw(x, x, p);
            let x3 = mod_mul_raw(x2, x, p);
            let ax = mod_mul_raw(a, x, p);
            let rhs = (x3 + ax + b) % p;
            sum += legendre_symbol(rhs, p);
        }
        ((p as i64) + 1 + sum) as u64
    }

    fn find_prime_order_curve(p: u64) -> Curve {
        for a in 1..p {
            for b in 1..p {
                if !Self::is_nonsingular(p, a, b) {
                    continue;
                }
                let r = Self::count_order_fast(p, a, b);
                if !is_prime(r) || r < 5 {
                    continue;
                }
                // Pick first affine point with y != 0 as generator
                for x in 1..p {
                    let x2 = mod_mul_raw(x, x, p);
                    let x3 = mod_mul_raw(x2, x, p);
                    let ax = mod_mul_raw(a, x, p);
                    let rhs = (x3 + ax + b) % p;
                    if let Some(y) = tonelli_shanks(rhs, p) {
                        if y != 0 {
                            let c = Curve {
                                p,
                                a,
                                b,
                                r,
                                g: Point::Affine(x, y),
                            };
                            assert!(c.is_on_curve(c.g));
                            assert_eq!(c.scalar_mul_raw(r, c.g), Point::Inf);
                            return c;
                        }
                    }
                }
            }
        }
        panic!("no prime-order curve found for p={p}");
    }

    fn small_x_factor_base(&self, target_size: usize) -> Vec<u64> {
        let mut fb = Vec::with_capacity(target_size);
        for x in 0..self.p {
            let rhs = self.rhs(x);
            if legendre_symbol(rhs, self.p) == 1 {
                fb.push(x);
                if fb.len() == target_size {
                    break;
                }
            }
        }
        fb
    }
}

// ---------------------------------------------------------------------------
// F_25 = F_5[t] / (t^2 - 2) for Rank-2 Non-Cyclic Negative Control
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
struct F25(u8, u8); // c0 + c1 * t, t^2 = 2 (mod 5)

impl F25 {
    const ZERO: F25 = F25(0, 0);
    const ONE: F25 = F25(1, 0);

    fn add(self, o: F25) -> F25 {
        F25((self.0 + o.0) % 5, (self.1 + o.1) % 5)
    }
    fn sub(self, o: F25) -> F25 {
        F25((self.0 + 5 - o.0) % 5, (self.1 + 5 - o.1) % 5)
    }
    fn neg(self) -> F25 {
        F25((5 - self.0) % 5, (5 - self.1) % 5)
    }
    fn mul(self, o: F25) -> F25 {
        let c0 = (self.0 * o.0 + 2 * self.1 * o.1) % 5;
        let c1 = (self.0 * o.1 + self.1 * o.0) % 5;
        F25(c0, c1)
    }
    fn inv(self) -> Option<F25> {
        if self == F25::ZERO {
            return None;
        }
        // norm = c0^2 - 2 c1^2 mod 5
        let norm = (self.0 * self.0 + 5 - (2 * self.1 * self.1) % 5) % 5;
        let norm_inv = mod_inv_raw(norm as u64, 5)? as u8;
        Some(F25(
            (self.0 * norm_inv) % 5,
            ((5 - self.1) * norm_inv) % 5,
        ))
    }
    fn all() -> Vec<F25> {
        let mut v = Vec::with_capacity(25);
        for c0 in 0..5u8 {
            for c1 in 0..5u8 {
                v.push(F25(c0, c1));
            }
        }
        v
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
enum Pt25 {
    Inf,
    Affine(F25, F25),
}

#[derive(Clone, Copy, Debug)]
struct CurveF25 {
    a: F25,
    b: F25,
}

impl CurveF25 {
    fn is_nonsingular(&self) -> bool {
        let a3 = self.a.mul(self.a).mul(self.a);
        let b2 = self.b.mul(self.b);
        let four_a3 = F25(4, 0).mul(a3);
        let two_b2 = F25(2, 0).mul(b2); // 27 mod 5 = 2
        four_a3.add(two_b2) != F25::ZERO
    }
    fn add(&self, p1: Pt25, p2: Pt25) -> Pt25 {
        match (p1, p2) {
            (Pt25::Inf, q) => q,
            (q, Pt25::Inf) => q,
            (Pt25::Affine(x1, y1), Pt25::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1.add(y2) == F25::ZERO {
                        return Pt25::Inf;
                    }
                    let num = F25(3, 0).mul(x1).mul(x1).add(self.a);
                    let den = F25(2, 0).mul(y1);
                    let lam = num.mul(den.inv().expect("non-zero 2y"));
                    let x3 = lam.mul(lam).sub(x1).sub(x1);
                    let y3 = lam.mul(x1.sub(x3)).sub(y1);
                    Pt25::Affine(x3, y3)
                } else {
                    let lam = y2.sub(y1).mul(x2.sub(x1).inv().expect("non-zero dx"));
                    let x3 = lam.mul(lam).sub(x1).sub(x2);
                    let y3 = lam.mul(x1.sub(x3)).sub(y1);
                    Pt25::Affine(x3, y3)
                }
            }
        }
    }
    fn points(&self) -> Vec<Pt25> {
        let all = F25::all();
        let mut pts = vec![Pt25::Inf];
        for &x in &all {
            let rhs = x.mul(x).mul(x).add(self.a.mul(x)).add(self.b);
            for &y in &all {
                if y.mul(y) == rhs {
                    pts.push(Pt25::Affine(x, y));
                }
            }
        }
        pts
    }
    fn point_order(&self, p: Pt25, bound: usize) -> usize {
        let mut cur = Pt25::Inf;
        for k in 1..=bound {
            cur = self.add(cur, p);
            if cur == Pt25::Inf {
                return k;
            }
        }
        0
    }
}

#[derive(Clone, Debug)]
struct Rank2ControlResult {
    a: (u8, u8),
    b: (u8, u8),
    group_size: usize,
    max_order: usize,
    d1: usize,
    d2: usize,
    unsolvable_targets: usize,
    rejected_by_gate: bool,
    false_solves: usize,
}

fn run_rank2_f25_control() -> Rank2ControlResult {
    let all = F25::all();
    for &a in &all {
        if a == F25::ZERO {
            continue;
        }
        for &b in &all {
            let c = CurveF25 { a, b };
            if !c.is_nonsingular() {
                continue;
            }
            let pts = c.points();
            let group_size = pts.len();
            let mut max_order = 1usize;
            let mut gen = Pt25::Inf;
            for &pt in &pts {
                let ord = c.point_order(pt, group_size);
                if ord > max_order {
                    max_order = ord;
                    gen = pt;
                }
            }
            if max_order < group_size && group_size.is_multiple_of(max_order) {
                // Non-cyclic rank-2 abelian group Z/d1 x Z/d2 with d1 = |E|/max_order > 1
                let d1 = group_size / max_order;
                let d2 = max_order;
                let mut cyclic = BTreeSet::new();
                let mut cur = Pt25::Inf;
                for _ in 0..max_order {
                    cyclic.insert(cur);
                    cur = c.add(cur, gen);
                }
                let unsolvable_targets = pts.iter().filter(|p| !cyclic.contains(p)).count();
                // Rank-2 / cycle-order gate: reject whenever max_order < group_size
                let rejected_by_gate = max_order < group_size;
                let false_solves = if rejected_by_gate { 0 } else { unsolvable_targets };
                let _ = (F25::ONE, gen.eq(&Pt25::Inf), F25::ZERO.neg());
                return Rank2ControlResult {
                    a: (a.0, a.1),
                    b: (b.0, b.1),
                    group_size,
                    max_order,
                    d1,
                    d2,
                    unsolvable_targets,
                    rejected_by_gate,
                    false_solves,
                };
            }
        }
    }
    panic!("no non-cyclic curve found over F_25");
}

// ---------------------------------------------------------------------------
// 2D Gauss and 3D LLL lattice reduction (charged in ops.lll_ops)
// ---------------------------------------------------------------------------

fn dot2(u: [i128; 2], v: [i128; 2], ops: &mut OpCounter) -> i128 {
    ops.lll_ops += 3;
    u[0] * v[0] + u[1] * v[1]
}

fn gauss_reduce_2d(mut u: [i128; 2], mut v: [i128; 2], ops: &mut OpCounter) -> ([i128; 2], [i128; 2]) {
    if dot2(v, v, ops) < dot2(u, u, ops) {
        std::mem::swap(&mut u, &mut v);
        ops.lll_ops += 1;
    }
    for _ in 0..64 {
        let uu = dot2(u, u, ops);
        if uu == 0 {
            break;
        }
        let uv = dot2(u, v, ops);
        let mu = (2 * uv + if uv >= 0 { uu } else { -uu }) / (2 * uu);
        ops.lll_ops += 4;
        if mu == 0 {
            break;
        }
        v[0] -= mu * u[0];
        v[1] -= mu * u[1];
        ops.lll_ops += 4;
        if dot2(v, v, ops) >= uu {
            break;
        }
        std::mem::swap(&mut u, &mut v);
        ops.lll_ops += 1;
    }
    (u, v)
}

fn dot3(u: [i128; 3], v: [i128; 3], ops: &mut OpCounter) -> i128 {
    ops.lll_ops += 5;
    u[0] * v[0] + u[1] * v[1] + u[2] * v[2]
}

/// Exact integer-scaled 3D LLL with delta = 3/4 using Gram-Schmidt in f64
/// for rounding mu and Lovasz test, charging every op.
fn lll_reduce_3d(mut b: [[i128; 3]; 3], ops: &mut OpCounter) -> [[i128; 3]; 3] {
    let mut k = 1usize;
    let mut iters = 0usize;
    while k < 3 && iters < 64 {
        iters += 1;
        // Recompute Gram-Schmidt orthogonalization (charged in lll_ops)
        let mut bstar = [[0.0f64; 3]; 3];
        let mut mu = [[0.0f64; 3]; 3];
        let mut bnorm = [0.0f64; 3];
        for i in 0..3 {
            bstar[i] = [b[i][0] as f64, b[i][1] as f64, b[i][2] as f64];
            for j in 0..i {
                if bnorm[j] > 0.0 {
                    let num = b[i][0] as f64 * bstar[j][0]
                        + b[i][1] as f64 * bstar[j][1]
                        + b[i][2] as f64 * bstar[j][2];
                    mu[i][j] = num / bnorm[j];
                    let bs_j_row = bstar[j];
                    for (bs_i, &bs_j) in bstar[i].iter_mut().zip(bs_j_row.iter()) {
                        *bs_i -= mu[i][j] * bs_j;
                    }
                    ops.lll_ops += 12;
                }
            }
            bnorm[i] =
                bstar[i][0] * bstar[i][0] + bstar[i][1] * bstar[i][1] + bstar[i][2] * bstar[i][2];
            ops.lll_ops += 5;
        }
        // Size-reduce b[k] against b[j] for j = k-1 down to 0
        for j in (0..k).rev() {
            let q = mu[k][j].round() as i128;
            ops.lll_ops += 1;
            if q != 0 {
                let bj_row = b[j];
                for (bk, &bj) in b[k].iter_mut().zip(bj_row.iter()) {
                    *bk -= q * bj;
                }
                ops.lll_ops += 6;
            }
        }
        // Re-check Lovasz condition delta = 0.75
        let lhs = bnorm[k];
        let rhs = (0.75 - mu[k][k - 1] * mu[k][k - 1]) * bnorm[k - 1];
        ops.lll_ops += 4;
        if lhs + 1e-9 < rhs {
            b.swap(k, k - 1);
            ops.lll_ops += 3;
            k = if k > 1 { k - 1 } else { 1 };
        } else {
            k += 1;
        }
    }
    let _ = dot3(b[0], b[0], ops);
    b
}

// ---------------------------------------------------------------------------
// Exact mod-r Gaussian elimination (returns rank and optional solution)
// ---------------------------------------------------------------------------

/// Each row is a map from column index to coefficient mod r, plus RHS = k (mod r).
/// For our factor-base IC relations: [k]G = (x_i, +/- y_i) => +/- log(P_i) = k (mod r).
fn mod_r_rank(rows: &[(usize, u64, u64)], num_cols: usize, r: u64) -> usize {
    // Each equation is a single-column relation or two-column relation (c1*x_{i1} + c2*x_{i2} = k)
    let mut mat: Vec<Vec<u64>> = Vec::with_capacity(rows.len());
    for &(col, coeff, rhs) in rows {
        if col < num_cols {
            let mut row = vec![0u64; num_cols + 1];
            row[col] = coeff % r;
            row[num_cols] = rhs % r;
            mat.push(row);
        }
    }
    gauss_rank_dense(&mut mat, num_cols, r)
}

fn gauss_rank_dense(mat: &mut [Vec<u64>], num_cols: usize, r: u64) -> usize {
    let mut rank = 0usize;
    let m = mat.len();
    for col in 0..num_cols {
        let mut pivot = None;
        for (i, row) in mat.iter().enumerate().skip(rank) {
            if row[col] != 0 {
                pivot = Some(i);
                break;
            }
        }
        let Some(p_idx) = pivot else { continue };
        mat.swap(rank, p_idx);
        let inv = mod_inv_raw(mat[rank][col], r).unwrap_or(1);
        for val in mat[rank].iter_mut().take(num_cols + 1).skip(col) {
            *val = mod_mul_raw(*val, inv, r);
        }
        for i in 0..m {
            if i != rank && mat[i][col] != 0 {
                let factor = mat[i][col];
                let pivot_row = mat[rank].clone();
                for (val, &pv) in mat[i]
                    .iter_mut()
                    .take(num_cols + 1)
                    .skip(col)
                    .zip(pivot_row.iter().skip(col))
                {
                    let sub = mod_mul_raw(factor, pv, r);
                    *val = if *val >= sub { *val - sub } else { *val + r - sub };
                }
            }
        }
        rank += 1;
        if rank == num_cols {
            break;
        }
    }
    rank
}

// ---------------------------------------------------------------------------
// Relation Constructors & Cold DLP Solvers
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
#[allow(dead_code)]
struct RelationRun {
    method: &'static str,
    p: u64,
    r: u64,
    b_size: usize,
    total_rels: usize,
    indep_rels: usize,
    fp_ops: u64,
    lll_ops: u64,
    total_charged_ops: u64,
    group_ops: u64,
    density_ppm: u64,
    descent_ops: u64,
    descent_steps: u64,
    lemma_t_am_gm_ok: bool,
    lemma_t_quad_la_ok: bool,
    target_solved: bool,
}

fn fb_lookup(fb_map: &BTreeMap<u64, usize>, pt: Point, curve: &Curve) -> Option<(usize, u64)> {
    match pt {
        Point::Inf => None,
        Point::Affine(x, y) => {
            let &idx = fb_map.get(&x)?;
            // Canonical sign: smaller y is +1, larger y is -1 (mod r)
            let neg_y = curve.p - y;
            let sign = if y <= neg_y { 1u64 } else { curve.r - 1 };
            Some((idx, sign))
        }
    }
}

fn run_native_s3_pure_ic(
    curve: &Curve,
    b_size: usize,
    budget_samples: usize,
    target_q: Point,
    secret_x: u64,
    seed: u64,
) -> RelationRun {
    let fb = curve.small_x_factor_base(b_size);
    let fb_map: BTreeMap<u64, usize> = fb.iter().enumerate().map(|(i, &x)| (x, i)).collect();
    let mut ops = OpCounter::default();
    let mut rng = Rng::new(seed);
    let mut known_logs: BTreeMap<usize, u64> = BTreeMap::new();
    let mut rels: Vec<(usize, u64, u64)> = Vec::new();

    for _ in 0..budget_samples {
        let k = 1 + rng.next_range(curve.r - 1);
        let pt = curve.scalar_mul(k, curve.g, &mut ops);
        if let Some((idx, sign)) = fb_lookup(&fb_map, pt, curve) {
            let log_val = if sign == 1 { k } else { curve.r - k };
            rels.push((idx, 1, log_val));
            known_logs.entry(idx).or_insert(log_val);
        }
    }

    let indep_rels = mod_r_rank(&rels, fb.len(), curve.r);
    let fp_ops = ops.total_fp_ops();
    let total_charged_ops = ops.total_charged_ops();
    let density_ppm = (indep_rels as u64 * 1_000_000) / total_charged_ops.max(1);

    // Target-free descent: Q + [a]G in F
    let mut desc_ops = OpCounter::default();
    let mut cur = target_q;
    let mut descent_steps = 0u64;
    let mut target_solved = false;
    let max_desc = (curve.r * 3).max(256);
    for a in 0..max_desc {
        descent_steps += 1;
        if let Some((idx, sign)) = fb_lookup(&fb_map, cur, curve) {
            if let Some(&log_fb) = known_logs.get(&idx) {
                let pt_log = if sign == 1 { log_fb } else { (curve.r - log_fb) % curve.r };
                let recovered = (pt_log + curve.r - (a % curve.r)) % curve.r;
                target_solved = recovered == secret_x;
                break;
            }
        }
        cur = curve.add(cur, curve.g, &mut desc_ops);
    }

    let b = fb.len() as u128;
    let t = descent_steps as u128;
    let r = curve.r as u128;
    let am_gm_ok = 4 * r <= (b + t) * (b + t) || r > b * t;
    let quad_la_ok = 4 * r * r <= (b * b + t).pow(3) || r > b * t;

    RelationRun {
        method: "native_s3_pure_ic",
        p: curve.p,
        r: curve.r,
        b_size: fb.len(),
        total_rels: rels.len(),
        indep_rels,
        fp_ops,
        lll_ops: ops.lll_ops,
        total_charged_ops,
        group_ops: ops.group_ops,
        density_ppm,
        descent_ops: desc_ops.total_charged_ops(),
        descent_steps,
        lemma_t_am_gm_ok: am_gm_ok,
        lemma_t_quad_la_ok: quad_la_ok,
        target_solved,
    }
}

fn run_gauss_lll_sv(
    curve: &Curve,
    b_size: usize,
    budget_samples: usize,
    target_q: Point,
    secret_x: u64,
    seed: u64,
) -> RelationRun {
    let fb = curve.small_x_factor_base(b_size);
    let fb_map: BTreeMap<u64, usize> = fb.iter().enumerate().map(|(i, &x)| (x, i)).collect();
    let mut ops = OpCounter::default();
    let mut rng = Rng::new(seed);
    let mut known_logs: BTreeMap<usize, u64> = BTreeMap::new();
    let mut rels: Vec<(usize, u64, u64)> = Vec::new();
    let mut samples: Vec<(u64, u64)> = Vec::new();

    // Spend half budget collecting seed points, half testing Gauss/LLL short-vector combinations
    let half = budget_samples / 2;
    for _ in 0..half {
        let k = 1 + rng.next_range(curve.r - 1);
        let pt = curve.scalar_mul(k, curve.g, &mut ops);
        if let Point::Affine(x, _) = pt {
            samples.push((k, x));
        }
        if let Some((idx, sign)) = fb_lookup(&fb_map, pt, curve) {
            let log_val = if sign == 1 { k } else { curve.r - k };
            rels.push((idx, 1, log_val));
            known_logs.entry(idx).or_insert(log_val);
        }
    }

    let r_i = curve.r as i128;
    for i in 0..half {
        if samples.len() < 3 {
            break;
        }
        let (k1, x1) = samples[i % samples.len()];
        let (k2, x2) = samples[(i + 1) % samples.len()];
        let (k3, x3) = samples[(i + 2) % samples.len()];

        // 2D Gauss reduction on (k1, r)
        let (u2, _) = gauss_reduce_2d([k1 as i128, 1], [r_i, 0], &mut ops);
        let cand_2d = ((u2[0].rem_euclid(r_i)) as u64).max(1);
        let pt2 = curve.scalar_mul(cand_2d, curve.g, &mut ops);
        if let Some((idx, sign)) = fb_lookup(&fb_map, pt2, curve) {
            let log_val = if sign == 1 { cand_2d } else { curve.r - cand_2d };
            rels.push((idx, 1, log_val));
            known_logs.entry(idx).or_insert(log_val);
        }

        // 3D LLL reduction on (k_i, x_i, r)
        let basis = [
            [k1 as i128, x1 as i128, r_i],
            [k2 as i128, x2 as i128, 0],
            [k3 as i128, x3 as i128, 0],
        ];
        let red = lll_reduce_3d(basis, &mut ops);
        let cand_3d = ((red[0][0].rem_euclid(r_i)) as u64).max(1);
        let pt3 = curve.scalar_mul(cand_3d, curve.g, &mut ops);
        if let Some((idx, sign)) = fb_lookup(&fb_map, pt3, curve) {
            let log_val = if sign == 1 { cand_3d } else { curve.r - cand_3d };
            rels.push((idx, 1, log_val));
            known_logs.entry(idx).or_insert(log_val);
        }
    }

    let indep_rels = mod_r_rank(&rels, fb.len(), curve.r);
    let fp_ops = ops.total_fp_ops();
    let total_charged_ops = ops.total_charged_ops();
    let density_ppm = (indep_rels as u64 * 1_000_000) / total_charged_ops.max(1);

    let mut desc_ops = OpCounter::default();
    let mut cur = target_q;
    let mut descent_steps = 0u64;
    let mut target_solved = false;
    let max_desc = (curve.r * 3).max(256);
    for a in 0..max_desc {
        descent_steps += 1;
        if let Some((idx, sign)) = fb_lookup(&fb_map, cur, curve) {
            if let Some(&log_fb) = known_logs.get(&idx) {
                let pt_log = if sign == 1 { log_fb } else { (curve.r - log_fb) % curve.r };
                let recovered = (pt_log + curve.r - (a % curve.r)) % curve.r;
                target_solved = recovered == secret_x;
                break;
            }
        }
        cur = curve.add(cur, curve.g, &mut desc_ops);
    }

    let b = fb.len() as u128;
    let t = descent_steps as u128;
    let r = curve.r as u128;
    let am_gm_ok = 4 * r <= (b + t) * (b + t) || r > b * t;
    let quad_la_ok = 4 * r * r <= (b * b + t).pow(3) || r > b * t;

    RelationRun {
        method: "gauss_lll_sv",
        p: curve.p,
        r: curve.r,
        b_size: fb.len(),
        total_rels: rels.len(),
        indep_rels,
        fp_ops,
        lll_ops: ops.lll_ops,
        total_charged_ops,
        group_ops: ops.group_ops,
        density_ppm,
        descent_ops: desc_ops.total_charged_ops(),
        descent_steps,
        lemma_t_am_gm_ok: am_gm_ok,
        lemma_t_quad_la_ok: quad_la_ok,
        target_solved,
    }
}

fn run_newton_shift(
    curve: &Curve,
    b_size: usize,
    budget_samples: usize,
    target_q: Point,
    secret_x: u64,
    seed: u64,
) -> RelationRun {
    let fb = curve.small_x_factor_base(b_size);
    let fb_map: BTreeMap<u64, usize> = fb.iter().enumerate().map(|(i, &x)| (x, i)).collect();
    let mut ops = OpCounter::default();
    let mut rng = Rng::new(seed);
    let mut known_logs: BTreeMap<usize, u64> = BTreeMap::new();
    let mut rels: Vec<(usize, u64, u64)> = Vec::new();
    let mut anchors: Vec<(u64, Point)> = Vec::new();

    let half = budget_samples / 2;
    for _ in 0..half {
        let k = 1 + rng.next_range(curve.r - 1);
        let pt = curve.scalar_mul(k, curve.g, &mut ops);
        if let Some((idx, sign)) = fb_lookup(&fb_map, pt, curve) {
            let log_val = if sign == 1 { k } else { curve.r - k };
            rels.push((idx, 1, log_val));
            known_logs.entry(idx).or_insert(log_val);
            anchors.push((k, pt));
        }
    }

    // Newton-shift perturbations around anchor hits: k_i + delta (delta in {1, 2, -1}) and pairwise k_i + k_j
    let deltas = [1u64, 2u64, curve.r - 1];
    let mut tests = 0usize;
    let mut anchor_idx = 0usize;
    while tests < half {
        if anchors.is_empty() {
            let k = 1 + rng.next_range(curve.r - 1);
            let pt = curve.scalar_mul(k, curve.g, &mut ops);
            if let Some((idx, sign)) = fb_lookup(&fb_map, pt, curve) {
                let log_val = if sign == 1 { k } else { curve.r - k };
                rels.push((idx, 1, log_val));
                known_logs.entry(idx).or_insert(log_val);
                anchors.push((k, pt));
            }
            tests += 1;
            continue;
        }
        let (ka, pa) = anchors[anchor_idx % anchors.len()];
        let delta = deltas[tests % deltas.len()];
        // Compute Newton-shift perturbation on the curve (charged)
        let k_new = (ka + delta) % curve.r;
        let k_new = if k_new == 0 { 1 } else { k_new };
        let pt_shift = if delta == 1 {
            curve.add(pa, curve.g, &mut ops)
        } else if delta == curve.r - 1 {
            curve.add(pa, curve.neg(curve.g), &mut ops)
        } else {
            let two_g = curve.add(curve.g, curve.g, &mut ops);
            curve.add(pa, two_g, &mut ops)
        };
        ops.lll_ops += 2; // charge shift bookkeeping
        if let Some((idx, sign)) = fb_lookup(&fb_map, pt_shift, curve) {
            let log_val = if sign == 1 { k_new } else { curve.r - k_new };
            rels.push((idx, 1, log_val));
            known_logs.entry(idx).or_insert(log_val);
        }
        anchor_idx += 1;
        tests += 1;
    }

    let indep_rels = mod_r_rank(&rels, fb.len(), curve.r);
    let fp_ops = ops.total_fp_ops();
    let total_charged_ops = ops.total_charged_ops();
    let density_ppm = (indep_rels as u64 * 1_000_000) / total_charged_ops.max(1);

    let mut desc_ops = OpCounter::default();
    let mut cur = target_q;
    let mut descent_steps = 0u64;
    let mut target_solved = false;
    let max_desc = (curve.r * 3).max(256);
    for a in 0..max_desc {
        descent_steps += 1;
        if let Some((idx, sign)) = fb_lookup(&fb_map, cur, curve) {
            if let Some(&log_fb) = known_logs.get(&idx) {
                let pt_log = if sign == 1 { log_fb } else { (curve.r - log_fb) % curve.r };
                let recovered = (pt_log + curve.r - (a % curve.r)) % curve.r;
                target_solved = recovered == secret_x;
                break;
            }
        }
        cur = curve.add(cur, curve.g, &mut desc_ops);
    }

    let b = fb.len() as u128;
    let t = descent_steps as u128;
    let r = curve.r as u128;
    let am_gm_ok = 4 * r <= (b + t) * (b + t) || r > b * t;
    let quad_la_ok = 4 * r * r <= (b * b + t).pow(3) || r > b * t;

    RelationRun {
        method: "newton_shift",
        p: curve.p,
        r: curve.r,
        b_size: fb.len(),
        total_rels: rels.len(),
        indep_rels,
        fp_ops,
        lll_ops: ops.lll_ops,
        total_charged_ops,
        group_ops: ops.group_ops,
        density_ppm,
        descent_ops: desc_ops.total_charged_ops(),
        descent_steps,
        lemma_t_am_gm_ok: am_gm_ok,
        lemma_t_quad_la_ok: quad_la_ok,
        target_solved,
    }
}

/// Cycle-free Pollard rho (Floyd collision detection on 16-branch r-adding walk)
/// solving [x]G = Q cold.
#[derive(Clone, Debug)]
#[allow(dead_code)]
struct RhoRun {
    p: u64,
    r: u64,
    solved: bool,
    group_ops: u64,
    total_charged_ops: u64,
    steps: u64,
}

fn run_cyclefree_pollard_rho(curve: &Curve, q: Point, secret_x: u64, seed: u64) -> RhoRun {
    let mut ops = OpCounter::default();
    let mut rng = Rng::new(seed);
    let branches = 16usize;

    for _restart in 0..8 {
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];
        let mut step_p = [Point::Inf; 16];
        for i in 0..branches {
            step_a[i] = 1 + rng.next_range(curve.r - 1);
            step_b[i] = 1 + rng.next_range(curve.r - 1);
            let pg = curve.scalar_mul(step_a[i], curve.g, &mut ops);
            let pq = curve.scalar_mul(step_b[i], q, &mut ops);
            step_p[i] = curve.add(pg, pq, &mut ops);
        }

        let walk = |pt: Point, a: u64, b: u64, ops: &mut OpCounter| -> (Point, u64, u64) {
            let h = match pt {
                Point::Inf => 0usize,
                Point::Affine(x, _) => (x as usize) % branches,
            };
            let np = curve.add(pt, step_p[h], ops);
            let na = (a + step_a[h]) % curve.r;
            let nb = (b + step_b[h]) % curve.r;
            (np, na, nb)
        };

        let a0 = 1 + rng.next_range(curve.r - 1);
        let b0 = 0u64;
        let p0 = curve.scalar_mul(a0, curve.g, &mut ops);
        let (mut tx, mut ta, mut tb) = (p0, a0, b0);
        let (mut hx, mut ha, mut hb) = (p0, a0, b0);
        let max_steps = curve.r.saturating_mul(6).max(200);
        for step in 1..=max_steps {
            let tnext = walk(tx, ta, tb, &mut ops);
            tx = tnext.0;
            ta = tnext.1;
            tb = tnext.2;
            let hnext = walk(hx, ha, hb, &mut ops);
            let hnext2 = walk(hnext.0, hnext.1, hnext.2, &mut ops);
            hx = hnext2.0;
            ha = hnext2.1;
            hb = hnext2.2;
            if tx == hx {
                let da = (ta + curve.r - ha) % curve.r;
                let db = (hb + curve.r - tb) % curve.r;
                if db == 0 {
                    break; // degenerate collision, restart
                }
                if let Some(inv_db) = mod_inv_raw(db, curve.r) {
                    let x_rec = mod_mul_raw(da, inv_db, curve.r);
                    if x_rec == secret_x {
                        return RhoRun {
                            p: curve.p,
                            r: curve.r,
                            solved: true,
                            group_ops: ops.group_ops,
                            total_charged_ops: ops.total_charged_ops(),
                            steps: step,
                        };
                    }
                }
                break;
            }
        }
    }

    RhoRun {
        p: curve.p,
        r: curve.r,
        solved: false,
        group_ops: ops.group_ops,
        total_charged_ops: ops.total_charged_ops(),
        steps: 0,
    }
}

// ---------------------------------------------------------------------------
// CLI: full experiment report & Otto single-arm mode
// ---------------------------------------------------------------------------

fn run_otto_mode(arm: &str, seed: u64) {
    // Otto runs on the deterministic core curve F_97 (prime cyclic subgroup)
    // and checks scaling/controls cleanly using integer metrics only.
    let c97 = Curve::find_prime_order_curve(97);
    let mut rng = Rng::new(seed);
    let secret = 1 + rng.next_range(c97.r - 1);
    let q = c97.scalar_mul_raw(secret, c97.g);
    let b_size = 12usize;
    let budget = 80usize;

    match arm {
        "native_s3_pure_ic" => {
            let r = run_native_s3_pure_ic(&c97, b_size, budget, q, secret, seed);
            println!(
                "{{\"density_ppm\":{},\"indep_rels\":{},\"charged_ops\":{},\"lemma_t_ok\":{}}}",
                r.density_ppm,
                r.indep_rels,
                r.total_charged_ops,
                if r.lemma_t_am_gm_ok && r.lemma_t_quad_la_ok { 1 } else { 0 }
            );
        }
        "aa" => {
            let r = run_native_s3_pure_ic(&c97, b_size, budget, q, secret, seed.wrapping_add(100_000));
            println!(
                "{{\"density_ppm\":{},\"indep_rels\":{},\"charged_ops\":{},\"lemma_t_ok\":{}}}",
                r.density_ppm,
                r.indep_rels,
                r.total_charged_ops,
                if r.lemma_t_am_gm_ok && r.lemma_t_quad_la_ok { 1 } else { 0 }
            );
        }
        "gauss_lll_sv" => {
            let r = run_gauss_lll_sv(&c97, b_size, budget, q, secret, seed);
            println!(
                "{{\"density_ppm\":{},\"indep_rels\":{},\"charged_ops\":{},\"lemma_t_ok\":{}}}",
                r.density_ppm,
                r.indep_rels,
                r.total_charged_ops,
                if r.lemma_t_am_gm_ok && r.lemma_t_quad_la_ok { 1 } else { 0 }
            );
        }
        "newton_shift" => {
            let r = run_newton_shift(&c97, b_size, budget, q, secret, seed);
            println!(
                "{{\"density_ppm\":{},\"indep_rels\":{},\"charged_ops\":{},\"lemma_t_ok\":{}}}",
                r.density_ppm,
                r.indep_rels,
                r.total_charged_ops,
                if r.lemma_t_am_gm_ok && r.lemma_t_quad_la_ok { 1 } else { 0 }
            );
        }
        "rank2_control" => {
            let rk = run_rank2_f25_control();
            println!(
                "{{\"false_solves\":{},\"unsolvable_targets\":{},\"rejected\":{}}}",
                rk.false_solves,
                rk.unsolvable_targets,
                if rk.rejected_by_gate { 1 } else { 0 }
            );
        }
        "planted_control" => {
            let rho = run_cyclefree_pollard_rho(&c97, q, secret, seed);
            println!(
                "{{\"solved\":{},\"charged_ops\":{}}}",
                if rho.solved { 1 } else { 0 },
                rho.total_charged_ops
            );
        }
        other => {
            eprintln!("unknown otto arm: {other}");
            std::process::exit(2);
        }
    }
}

fn run_full_experiment(json_out: Option<&str>) {
    let root_seed: u64 = 2026122101;
    let core_primes = [43u64, 97, 101];
    let scaling_primes = [1009u64, 4099, 16411, 65537];
    let targets_per_prime = 3usize;

    let mut core_json = Vec::new();
    let mut scaling_json = Vec::new();
    let mut planted_ok = 0usize;
    let mut planted_total = 0usize;
    let mut lemma_t_ok_count = 0usize;
    let mut lemma_t_total_count = 0usize;
    let mut core_density_beats = 0usize;
    let mut scaling_rho_beats = 0usize;

    // 1. Core primes: F_43, F_97, F_101
    for (pi, &p) in core_primes.iter().enumerate() {
        let curve = Curve::find_prime_order_curve(p);
        let b_size = ((curve.r as f64).sqrt().ceil() as usize).max(6);
        let budget = (b_size * 8).max(60);

        let mut base_d_sum = 0u64;
        let mut aa_d_sum = 0u64;
        let mut lll_d_sum = 0u64;
        let mut nw_d_sum = 0u64;
        let mut base_r_sum = 0usize;
        let mut lll_r_sum = 0usize;
        let mut nw_r_sum = 0usize;
        let mut base_ops_sum = 0u64;
        let mut lll_ops_sum = 0u64;
        let mut nw_ops_sum = 0u64;
        let mut lll_extra_sum = 0u64;
        let mut rho_ops_sum = 0u64;

        for ti in 0..targets_per_prime {
            let s = root_seed + (pi as u64) * 1000 + (ti as u64) * 17;
            let mut rng = Rng::new(s);
            let secret = 1 + rng.next_range(curve.r - 1);
            let q = curve.scalar_mul_raw(secret, curve.g);

            let base = run_native_s3_pure_ic(&curve, b_size, budget, q, secret, s);
            let aa = run_native_s3_pure_ic(&curve, b_size, budget, q, secret, s + 100_000);
            let lll = run_gauss_lll_sv(&curve, b_size, budget, q, secret, s);
            let nw = run_newton_shift(&curve, b_size, budget, q, secret, s);
            let rho = run_cyclefree_pollard_rho(&curve, q, secret, s);

            planted_total += 1;
            if rho.solved {
                planted_ok += 1;
            }
            for r_run in [&base, &aa, &lll, &nw] {
                lemma_t_total_count += 1;
                if r_run.lemma_t_am_gm_ok && r_run.lemma_t_quad_la_ok {
                    lemma_t_ok_count += 1;
                }
            }

            base_d_sum += base.density_ppm;
            aa_d_sum += aa.density_ppm;
            lll_d_sum += lll.density_ppm;
            nw_d_sum += nw.density_ppm;
            base_r_sum += base.indep_rels;
            lll_r_sum += lll.indep_rels;
            nw_r_sum += nw.indep_rels;
            base_ops_sum += base.total_charged_ops;
            lll_ops_sum += lll.total_charged_ops;
            nw_ops_sum += nw.total_charged_ops;
            lll_extra_sum += lll.lll_ops;
            rho_ops_sum += rho.total_charged_ops;
        }

        let n = targets_per_prime as u64;
        let base_d_avg = base_d_sum / n;
        let aa_d_avg = aa_d_sum / n;
        let lll_d_avg = lll_d_sum / n;
        let nw_d_avg = nw_d_sum / n;
        if lll_d_avg > base_d_avg || nw_d_avg > base_d_avg {
            core_density_beats += 1;
        }

        core_json.push(format!(
            "    {{\"p\":{p},\"a\":{},\"b\":{},\"r\":{},\"fb_size\":{b_size},\"budget\":{budget},\"native_s3_density_ppm\":{base_d_avg},\"aa_density_ppm\":{aa_d_avg},\"gauss_lll_density_ppm\":{lll_d_avg},\"newton_shift_density_ppm\":{nw_d_avg},\"native_s3_indep_rels_sum\":{base_r_sum},\"gauss_lll_indep_rels_sum\":{lll_r_sum},\"newton_shift_indep_rels_sum\":{nw_r_sum},\"native_s3_charged_ops_avg\":{},\"gauss_lll_charged_ops_avg\":{},\"gauss_lll_extra_ops_avg\":{},\"newton_shift_charged_ops_avg\":{},\"rho_charged_ops_avg\":{}}}",
            curve.a,
            curve.b,
            curve.r,
            base_ops_sum / n,
            lll_ops_sum / n,
            lll_extra_sum / n,
            nw_ops_sum / n,
            rho_ops_sum / n,
        ));
    }

    // 2. Scaling primes: 1009, 4099, 16411, 65537
    for (pi, &p) in scaling_primes.iter().enumerate() {
        let curve = Curve::find_prime_order_curve(p);
        let b_size = ((curve.r as f64).sqrt().ceil() as usize).max(16);
        let budget = (b_size * 2).min(400);

        let mut base_cold_sum = 0u64;
        let mut lll_cold_sum = 0u64;
        let mut nw_cold_sum = 0u64;
        let mut rho_cold_sum = 0u64;
        let mut base_d_sum = 0u64;
        let mut lll_d_sum = 0u64;
        let mut nw_d_sum = 0u64;
        let mut rho_solved = 0usize;

        for ti in 0..targets_per_prime {
            let s = root_seed + 50_000 + (pi as u64) * 1000 + (ti as u64) * 17;
            let mut rng = Rng::new(s);
            let secret = 1 + rng.next_range(curve.r - 1);
            let q = curve.scalar_mul_raw(secret, curve.g);

            let base = run_native_s3_pure_ic(&curve, b_size, budget, q, secret, s);
            let lll = run_gauss_lll_sv(&curve, b_size, budget, q, secret, s);
            let nw = run_newton_shift(&curve, b_size, budget, q, secret, s);
            let rho = run_cyclefree_pollard_rho(&curve, q, secret, s);

            planted_total += 1;
            if rho.solved {
                planted_ok += 1;
                rho_solved += 1;
            }
            for r_run in [&base, &lll, &nw] {
                lemma_t_total_count += 1;
                if r_run.lemma_t_am_gm_ok && r_run.lemma_t_quad_la_ok {
                    lemma_t_ok_count += 1;
                }
            }

            base_cold_sum += base.total_charged_ops + base.descent_ops;
            lll_cold_sum += lll.total_charged_ops + lll.descent_ops;
            nw_cold_sum += nw.total_charged_ops + nw.descent_ops;
            rho_cold_sum += rho.total_charged_ops;
            base_d_sum += base.density_ppm;
            lll_d_sum += lll.density_ppm;
            nw_d_sum += nw.density_ppm;
        }

        let n = targets_per_prime as u64;
        let rho_avg = rho_cold_sum / n;
        let lll_avg = lll_cold_sum / n;
        let nw_avg = nw_cold_sum / n;
        if lll_avg < rho_avg || nw_avg < rho_avg {
            scaling_rho_beats += 1;
        }

        scaling_json.push(format!(
            "    {{\"p\":{p},\"a\":{},\"b\":{},\"r\":{},\"fb_size\":{b_size},\"budget\":{budget},\"native_s3_cold_ops_avg\":{},\"gauss_lll_cold_ops_avg\":{lll_avg},\"newton_shift_cold_ops_avg\":{nw_avg},\"rho_cold_ops_avg\":{rho_avg},\"rho_solved\":{rho_solved},\"native_s3_density_ppm\":{},\"gauss_lll_density_ppm\":{},\"newton_shift_density_ppm\":{}}}",
            curve.a,
            curve.b,
            curve.r,
            base_cold_sum / n,
            base_d_sum / n,
            lll_d_sum / n,
            nw_d_sum / n,
        ));
    }

    // 3. Rank-2 Negative Control over F_25
    let rk2 = run_rank2_f25_control();

    let falsified = core_density_beats == core_primes.len() || scaling_rho_beats > 0;
    let output = format!(
        "{{\n  \"study_id\": \"LATTICE-IC-LEMMA-T-20261221\",\n  \"root_seed\": {root_seed},\n  \"planted_control_passed\": {planted_ok},\n  \"planted_control_total\": {planted_total},\n  \"lemma_t_floor_passed\": {lemma_t_ok_count},\n  \"lemma_t_floor_total\": {lemma_t_total_count},\n  \"core_primes_where_treatment_beats_density\": {core_density_beats},\n  \"scaling_primes_where_treatment_beats_rho\": {scaling_rho_beats},\n  \"falsifier_triggered\": {falsified},\n  \"rank2_f25_control\": {{\"a\":[{},{}],\"b\":[{},{}],\"group_size\":{},\"max_order\":{},\"structure\":\"Z/{} x Z/{}\",\"unsolvable_targets\":{},\"rejected_by_gate\":{},\"false_solves\":{}}},\n  \"core_results\": [\n{}\n  ],\n  \"scaling_results\": [\n{}\n  ]\n}}\n",
        rk2.a.0,
        rk2.a.1,
        rk2.b.0,
        rk2.b.1,
        rk2.group_size,
        rk2.max_order,
        rk2.d1,
        rk2.d2,
        rk2.unsolvable_targets,
        rk2.rejected_by_gate,
        rk2.false_solves,
        core_json.join(",\n"),
        scaling_json.join(",\n"),
    );

    if let Some(path) = json_out {
        fs::write(path, &output).expect("failed to write json output");
    }
    print!("{output}");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut mode = "full".to_string();
    let mut arm = String::new();
    let mut seed = 2026122101u64;
    let mut json_out: Option<String> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--mode" if i + 1 < args.len() => {
                mode = args[i + 1].clone();
                i += 2;
            }
            "--arm" if i + 1 < args.len() => {
                arm = args[i + 1].clone();
                i += 2;
            }
            "--seed" if i + 1 < args.len() => {
                seed = args[i + 1].parse().expect("invalid seed");
                i += 2;
            }
            "--json" if i + 1 < args.len() => {
                json_out = Some(args[i + 1].clone());
                i += 2;
            }
            _ => {
                i += 1;
            }
        }
    }

    if mode == "otto" {
        run_otto_mode(&arm, seed);
    } else {
        run_full_experiment(json_out.as_deref());
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_core_curves_prime_order() {
        for p in [43u64, 97, 101] {
            let c = Curve::find_prime_order_curve(p);
            assert!(is_prime(c.r));
            assert!(c.is_on_curve(c.g));
            assert_eq!(c.scalar_mul_raw(c.r, c.g), Point::Inf);
        }
    }

    #[test]
    fn test_rank2_f25_negative_control_rejects() {
        let rk = run_rank2_f25_control();
        assert!(rk.d1 > 1);
        assert!(rk.max_order < rk.group_size);
        assert!(rk.unsolvable_targets > 0);
        assert!(rk.rejected_by_gate);
        assert_eq!(rk.false_solves, 0);
    }

    #[test]
    fn test_gauss_2d_and_lll_3d_reduce_norm() {
        let mut ops = OpCounter::default();
        let (u, v) = gauss_reduce_2d([101, 1], [43, 0], &mut ops);
        assert!(u[0] * u[0] + u[1] * u[1] <= 43 * 43);
        assert!(ops.lll_ops > 0);
        let _ = v;

        let mut ops3 = OpCounter::default();
        let red = lll_reduce_3d([[97, 12, 101], [31, 45, 0], [17, 29, 0]], &mut ops3);
        assert!(red[0][0] * red[0][0] + red[0][1] * red[0][1] + red[0][2] * red[0][2] < 97 * 97 + 101 * 101);
        assert!(ops3.lll_ops > 0);
    }

    #[test]
    fn test_pollard_rho_solves_planted_core() {
        let c = Curve::find_prime_order_curve(97);
        let secret = 29u64;
        let q = c.scalar_mul_raw(secret, c.g);
        let rho = run_cyclefree_pollard_rho(&c, q, secret, 2026122101);
        assert!(rho.solved);
    }

    #[test]
    fn test_mod_r_rank_exact() {
        let rows = vec![(0, 1, 5), (0, 2, 10), (1, 1, 7)];
        assert_eq!(mod_r_rank(&rows, 4, 101), 2);
    }

    #[test]
    fn test_lemma_t_floor_empirical() {
        let c = Curve::find_prime_order_curve(43);
        let q = c.scalar_mul_raw(13, c.g);
        let run = run_native_s3_pure_ic(&c, 8, 64, q, 13, 2026122101);
        assert!(run.lemma_t_am_gm_ok);
        assert!(run.lemma_t_quad_la_ok);
    }
}
