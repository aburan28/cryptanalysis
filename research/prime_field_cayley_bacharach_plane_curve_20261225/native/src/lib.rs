#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};

/// Deterministic SplitMix64 PRNG matching `splitmix64-v1` in SEEDS.json.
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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

/// Counted field-operation tracker (`fmul_eq = ops30 = fmul + 30 * finv`).
#[derive(Clone, Copy, Debug, Default)]
pub struct FieldOps {
    pub fmul: u64,
    pub finv: u64,
}

impl FieldOps {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }

    pub fn add_assign(&mut self, other: FieldOps) {
        self.fmul += other.fmul;
        self.finv += other.finv;
    }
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
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn fp_mul_raw(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64, ops: &mut FieldOps) -> u64 {
    ops.fmul += 1;
    fp_mul_raw(a, b, p)
}

#[inline]
pub fn fp_pow_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul_raw(acc, base, p);
        }
        base = fp_mul_raw(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64, ops: &mut FieldOps) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul(acc, base, p, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_mul(base, base, p, ops);
        }
    }
    acc
}

pub fn fp_inv_raw(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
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

#[inline]
pub fn fp_inv(a: u64, p: u64, ops: &mut FieldOps) -> Option<u64> {
    ops.finv += 1;
    fp_inv_raw(a, p)
}

/// Deterministic Miller-Rabin primality test exact for all `u64`.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &sp in &SMALL {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = fp_pow_raw(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = fp_mul_raw(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

/// Tonelli-Shanks square root modulo odd prime `p`, with counted field ops.
pub fn fp_sqrt(n: u64, p: u64, ops: &mut FieldOps) -> Option<u64> {
    if n == 0 {
        return Some(0);
    }
    if fp_pow(n, (p - 1) / 2, p, ops) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow(n, (p + 1) / 4, p, ops));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while fp_pow_raw(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p, ops);
    let mut t = fp_pow(n, q, p, ops);
    let mut r = fp_pow(n, q.div_ceil(2), p, ops);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = fp_mul(t, t, p, ops);
        while tt != 1 {
            tt = fp_mul(tt, tt, p, ops);
            i += 1;
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = fp_mul(b, b, p, ops);
        }
        m = i;
        c = fp_mul(b, b, p, ops);
        t = fp_mul(t, c, p, ops);
        r = fp_mul(r, b, p, ops);
    }
    Some(r)
}

/// Short-Weierstrass curve `E: y^2 = x^3 + a x + b` over prime `F_p`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub bits: u32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

impl Curve {
    pub fn rhs(&self, x: u64, ops: &mut FieldOps) -> u64 {
        let x2 = fp_mul(x, x, self.p, ops);
        let x3 = fp_mul(x2, x, self.p, ops);
        let ax = fp_mul(self.a, x, self.p, ops);
        fp_add(fp_add(x3, ax, self.p), self.b, self.p)
    }

    pub fn rhs_raw(&self, x: u64) -> u64 {
        let x2 = fp_mul_raw(x, x, self.p);
        let x3 = fp_mul_raw(x2, x, self.p);
        let ax = fp_mul_raw(self.a, x, self.p);
        fp_add(fp_add(x3, ax, self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                x < self.p && y < self.p && fp_mul_raw(y, y, self.p) == self.rhs_raw(x)
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, fp_neg(y, self.p)),
        }
    }

    /// Canonicalize `+-P` to `(x, min(y, p - y))`, returning `(canon_pt, sign)` where `pt = sign * canon_pt`.
    pub fn canonicalize(&self, pt: Point) -> (Point, i8) {
        match pt {
            Point::Inf => (Point::Inf, 1),
            Point::Affine(x, y) => {
                let ny = fp_neg(y, self.p);
                if y <= ny {
                    (Point::Affine(x, y), 1)
                } else {
                    (Point::Affine(x, ny), -1)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point, ops: &mut FieldOps) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if fp_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = fp_add(
                        fp_mul(3, fp_mul(x1, x1, self.p, ops), self.p, ops),
                        self.a,
                        self.p,
                    );
                    let den = fp_add(y1, y1, self.p);
                    let inv = match fp_inv(den, self.p, ops) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = fp_mul(num, inv, self.p, ops);
                    let x3 = fp_sub(
                        fp_sub(fp_mul(lam, lam, self.p, ops), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p, ops), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, self.p);
                    let den = fp_sub(x2, x1, self.p);
                    let inv = fp_inv(den, self.p, ops).expect("distinct x");
                    let lam = fp_mul(num, inv, self.p, ops);
                    let x3 = fp_sub(
                        fp_sub(fp_mul(lam, lam, self.p, ops), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p, ops), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add_raw(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = FieldOps::default();
        self.add(p1, p2, &mut dummy)
    }

    pub fn scalar_mul_raw(&self, mut pt: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_raw(acc, pt);
            }
            k >>= 1;
            if k > 0 {
                pt = self.add_raw(pt, pt);
            }
        }
        acc
    }

    pub fn sum_points_raw(&self, pts: &[Point]) -> Point {
        let mut acc = Point::Inf;
        for &pt in pts {
            acc = self.add_raw(acc, pt);
        }
        acc
    }
}

/// Exact point count `#E(F_p)` using O(p) Legendre table (fast and 100% exact for p <= 2^18).
pub fn count_curve_order_exact(p: u64, a: u64, b: u64) -> u64 {
    let mut qr = vec![-1i8; p as usize];
    qr[0] = 0;
    for s in 1..=((p - 1) / 2) {
        let sq = ((s * s) % p) as usize;
        qr[sq] = 1;
    }
    let mut sum: i64 = (p + 1) as i64;
    for x in 0..p {
        let x2 = (x * x) % p;
        let x3 = (x2 * x) % p;
        let rhs = (x3 + (a * x) % p + b) % p;
        sum += qr[rhs as usize] as i64;
    }
    sum as u64
}

/// Sample a prime `p` of exact bit-length `bits` (`2^(bits-1) <= p < 2^bits`).
pub fn sample_prime_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if cand > 3 && is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Deterministically sample a non-anomalous prime-order curve `E(F_p)` with `j(E) not in {0, 1728}`.
pub fn sample_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> (Curve, Point) {
    loop {
        let p = sample_prime_bits(bits, rng);
        for _ in 0..64 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let disc = fp_add(
                fp_mul_raw(4, fp_mul_raw(a, fp_mul_raw(a, a, p), p), p),
                fp_mul_raw(27, fp_mul_raw(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let order = count_curve_order_exact(p, a, b);
            if order != p && is_prime_u64(order) {
                let curve = Curve {
                    p,
                    a,
                    b,
                    order,
                    bits,
                };
                // Pick deterministic generator G != Inf
                let mut ops = FieldOps::default();
                for _ in 0..256 {
                    let x = rng.gen_range(p);
                    let rhs = curve.rhs_raw(x);
                    if let Some(y) = fp_sqrt(rhs, p, &mut ops) {
                        if y != 0 {
                            let g = Point::Affine(x, y);
                            if curve.scalar_mul_raw(g, order) == Point::Inf {
                                return (curve, g);
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Univariate polynomial over `F_p` in ascending degree order (`coeffs[i]` = coeff of `x^i`).
fn poly_trim(v: &mut Vec<u64>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

pub fn poly_mul(a: &[u64], b: &[u64], p: u64, ops: &mut FieldOps) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            let prod = fp_mul(ai, bj, p, ops);
            out[i + j] = fp_add(out[i + j], prod, p);
        }
    }
    poly_trim(&mut out);
    out
}

pub fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for i in 0..n {
        let ai = if i < a.len() { a[i] } else { 0 };
        let bi = if i < b.len() { b[i] } else { 0 };
        out[i] = fp_sub(ai, bi, p);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_eval(poly: &[u64], x: u64, p: u64, ops: &mut FieldOps) -> u64 {
    let mut acc = 0u64;
    for &c in poly.iter().rev() {
        acc = fp_add(fp_mul(acc, x, p, ops), c, p);
    }
    acc
}

/// Build monic polynomial `prod_{x_i in xs} (x - x_i)` over `F_p`.
pub fn poly_from_roots(xs: &[u64], p: u64, ops: &mut FieldOps) -> Vec<u64> {
    let mut poly = vec![1u64];
    for &r in xs {
        let mut next = vec![0u64; poly.len() + 1];
        let nr = fp_neg(r, p);
        for (i, &c) in poly.iter().enumerate() {
            next[i] = fp_add(next[i], fp_mul(c, nr, p, ops), p);
            next[i + 1] = fp_add(next[i + 1], c, p);
        }
        poly = next;
    }
    poly_trim(&mut poly);
    poly
}

/// Exact Euclidean division `num = q * den + rem` over `F_p[x]`, where `den` is monic.
pub fn poly_div_rem_monic(
    num: &[u64],
    den: &[u64],
    p: u64,
    ops: &mut FieldOps,
) -> (Vec<u64>, Vec<u64>) {
    let mut rem = num.to_vec();
    poly_trim(&mut rem);
    let mut d = den.to_vec();
    poly_trim(&mut d);
    assert!(!d.is_empty() && *d.last().unwrap() == 1, "den must be monic");
    let ddeg = d.len() - 1;
    if rem.len() <= ddeg {
        return (Vec::new(), rem);
    }
    let mut q = vec![0u64; rem.len() - ddeg];
    while rem.len() > ddeg {
        let shift = rem.len() - 1 - ddeg;
        let lc = rem[rem.len() - 1];
        q[shift] = lc;
        rem.pop();
        if lc != 0 {
            for j in 0..ddeg {
                let sub = fp_mul(lc, d[j], p, ops);
                rem[shift + j] = fp_sub(rem[shift + j], sub, p);
            }
        }
        poly_trim(&mut rem);
    }
    poly_trim(&mut q);
    (q, rem)
}

/// Compute a basis of the right nullspace of an `rows x cols` matrix over `F_p`.
pub fn rref_nullspace_fp(
    mut mat: Vec<Vec<u64>>,
    cols: usize,
    p: u64,
    ops: &mut FieldOps,
) -> Vec<Vec<u64>> {
    let rows = mat.len();
    let mut pivot_cols = Vec::new();
    let mut is_pivot = vec![false; cols];
    let mut r = 0usize;
    for c in 0..cols {
        if r >= rows {
            break;
        }
        let mut piv = None;
        for (i, row) in mat.iter().enumerate().skip(r) {
            if row[c] != 0 {
                piv = Some(i);
                break;
            }
        }
        let Some(pi) = piv else {
            continue;
        };
        mat.swap(r, pi);
        let inv = fp_inv(mat[r][c], p, ops).expect("nonzero pivot");
        for val in mat[r].iter_mut().skip(c) {
            if *val != 0 {
                *val = fp_mul(*val, inv, p, ops);
            }
        }
        let pivot_row = mat[r].clone();
        for (i, row) in mat.iter_mut().enumerate() {
            if i == r || row[c] == 0 {
                continue;
            }
            let factor = row[c];
            row[c] = 0;
            for j in (c + 1)..cols {
                if pivot_row[j] != 0 {
                    let sub = fp_mul(factor, pivot_row[j], p, ops);
                    row[j] = fp_sub(row[j], sub, p);
                }
            }
        }
        pivot_cols.push((r, c));
        is_pivot[c] = true;
        r += 1;
    }
    let mut basis = Vec::new();
    for free_c in 0..cols {
        if is_pivot[free_c] {
            continue;
        }
        let mut vec_null = vec![0u64; cols];
        vec_null[free_c] = 1;
        for &(pr, pc) in &pivot_cols {
            vec_null[pc] = fp_neg(mat[pr][free_c], p);
        }
        basis.push(vec_null);
    }
    basis
}

/// Extract the unique residual point `P_res` from `U(x) + y * V(x) = 0` after dividing
/// `R(x) = U(x)^2 - (x^3 + Ax + B) V(x)^2` by `prod_{i} (x - x_i)`.
/// Returns `(residual_point, remainder_was_zero)`.
fn extract_one_residual_from_uv(
    curve: &Curve,
    u: &[u64],
    v: &[u64],
    fixed_pts: &[Point],
    ops: &mut FieldOps,
) -> (Point, bool) {
    let p = curve.p;
    let u2 = poly_mul(u, u, p, ops);
    let v2 = poly_mul(v, v, p, ops);
    let ec_rhs = [curve.b, curve.a, 0, 1];
    let rhs_v2 = poly_mul(&ec_rhs, &v2, p, ops);
    let res_poly = poly_sub(&u2, &rhs_v2, p);

    let xs: Vec<u64> = fixed_pts
        .iter()
        .map(|pt| match *pt {
            Point::Affine(x, _) => x,
            Point::Inf => panic!("fixed point cannot be Inf"),
        })
        .collect();
    let d_poly = poly_from_roots(&xs, p, ops);
    let (q, rem) = poly_div_rem_monic(&res_poly, &d_poly, p, ops);
    if !rem.is_empty() {
        return (Point::Inf, false);
    }
    if q.len() <= 1 {
        // Degree dropped => residual point is Inf (sum of fixed points == O)
        return (Point::Inf, true);
    }
    assert_eq!(q.len(), 2, "quotient must be linear for 1-residual");
    let inv_q1 = fp_inv(q[1], p, ops).expect("nonzero linear lc");
    let x_res = fp_mul(fp_neg(q[0], p), inv_q1, p, ops);
    let vx = poly_eval(v, x_res, p, ops);
    let ux = poly_eval(u, x_res, p, ops);
    if vx != 0 {
        let inv_vx = fp_inv(vx, p, ops).expect("nonzero V(x_res)");
        let y_res = fp_mul(fp_neg(ux, p), inv_vx, p, ops);
        (Point::Affine(x_res, y_res), true)
    } else {
        // V(x_res) = U(x_res) = 0 => vertical chord (x_res, +-y): pick opposite of fixed point with same x
        for &fp in fixed_pts {
            if let Point::Affine(xf, yf) = fp {
                if xf == x_res {
                    return (Point::Affine(x_res, fp_neg(yf, p)), true);
                }
            }
        }
        // Fallback: 2-torsion y = 0
        (Point::Affine(x_res, 0), true)
    }
}

/// `d = 1` Secant Line interpolation through 2 affine points `P_1, P_2` -> `P_3` (`P_1+P_2+P_3 == O`).
pub fn interp_d1_line(curve: &Curve, p1: Point, p2: Point, ops: &mut FieldOps) -> Point {
    let sum = curve.add(p1, p2, ops);
    curve.neg(sum)
}

/// Evaluate conic `c0 x^2 + c1 xy + c2 y^2 + c3 x + c4 y + c5` at `(x, y)`.
pub fn eval_conic_p2(coeffs: &[u64; 6], pt: Point, p: u64) -> u64 {
    let Point::Affine(x, y) = pt else {
        return coeffs[2];
    };
    let x2 = fp_mul_raw(x, x, p);
    let xy = fp_mul_raw(x, y, p);
    let y2 = fp_mul_raw(y, y, p);
    let mut s = fp_mul_raw(coeffs[0], x2, p);
    s = fp_add(s, fp_mul_raw(coeffs[1], xy, p), p);
    s = fp_add(s, fp_mul_raw(coeffs[2], y2, p), p);
    s = fp_add(s, fp_mul_raw(coeffs[3], x, p), p);
    s = fp_add(s, fp_mul_raw(coeffs[4], y, p), p);
    fp_add(s, coeffs[5], p)
}

/// `d = 2` 6-point Conic interpolation through 5 distinct affine points via exact `5 x 6` nullspace.
/// Returns `(P_6, conic_coeffs, zero_remainder)`.
pub fn interp_d2_conic(
    curve: &Curve,
    pts: &[Point; 5],
    ops: &mut FieldOps,
) -> (Point, [u64; 6], bool) {
    let p = curve.p;
    let mut mat = Vec::with_capacity(5);
    for &pt in pts {
        let Point::Affine(x, y) = pt else {
            panic!("conic inputs must be affine");
        };
        let x2 = fp_mul(x, x, p, ops);
        let xy = fp_mul(x, y, p, ops);
        let y2 = fp_mul(y, y, p, ops);
        mat.push(vec![x2, xy, y2, x, y, 1]);
    }
    let ns = rref_nullspace_fp(mat, 6, p, ops);
    assert_eq!(ns.len(), 1, "Riemann-Roch guarantees nullity == 1 for 5 distinct points on E");
    let c = [ns[0][0], ns[0][1], ns[0][2], ns[0][3], ns[0][4], ns[0][5]];
    // Substitute y^2 = x^3 + A x + B => U_2(x) + y V_2(x)
    let u0 = fp_add(c[5], fp_mul(c[2], curve.b, p, ops), p);
    let u1 = fp_add(c[3], fp_mul(c[2], curve.a, p, ops), p);
    let u2 = c[0];
    let u3 = c[2];
    let mut u = vec![u0, u1, u2, u3];
    let mut v = vec![c[4], c[1]];
    poly_trim(&mut u);
    poly_trim(&mut v);
    let (p6, ok_rem) = extract_one_residual_from_uv(curve, &u, &v, pts, ops);
    (p6, c, ok_rem)
}

/// `d = 3` 9-point Cayley-Bacharach Cubic interpolation through 8 distinct affine points via exact
/// `8 x 9` nullspace in quotient basis `L(9O) = {1, x, x^2, x^3, x^4, y, xy, x^2 y, x^3 y}`.
/// Returns `(P_9, quotient_coeffs, zero_remainder)`.
pub fn interp_d3_cubic(
    curve: &Curve,
    pts: &[Point; 8],
    ops: &mut FieldOps,
) -> (Point, [u64; 9], bool) {
    let p = curve.p;
    let mut mat = Vec::with_capacity(8);
    for &pt in pts {
        let Point::Affine(x, y) = pt else {
            panic!("cubic inputs must be affine");
        };
        let x2 = fp_mul(x, x, p, ops);
        let x3 = fp_mul(x2, x, p, ops);
        let x4 = fp_mul(x3, x, p, ops);
        let xy = fp_mul(x, y, p, ops);
        let x2y = fp_mul(x2, y, p, ops);
        let x3y = fp_mul(x3, y, p, ops);
        mat.push(vec![1, x, x2, x3, x4, y, xy, x2y, x3y]);
    }
    let ns = rref_nullspace_fp(mat, 9, p, ops);
    assert_eq!(ns.len(), 1, "Riemann-Roch guarantees nullity == 1 for 8 distinct points on E");
    let mut coeff = [0u64; 9];
    coeff.copy_from_slice(&ns[0]);
    let mut u = vec![coeff[0], coeff[1], coeff[2], coeff[3], coeff[4]];
    let mut v = vec![coeff[5], coeff[6], coeff[7], coeff[8]];
    poly_trim(&mut u);
    poly_trim(&mut v);
    let (p9, ok_rem) = extract_one_residual_from_uv(curve, &u, &v, pts, ops);
    (p9, coeff, ok_rem)
}

/// Evaluate a full 10-monomial `P^2` cubic `{1, x, y, x^2, xy, y^2, x^3, x^2 y, x y^2, y^3}` at `pt`.
pub fn eval_cubic_p2(c: &[u64; 10], pt: Point, p: u64) -> u64 {
    let Point::Affine(x, y) = pt else {
        return c[9];
    };
    let x2 = fp_mul_raw(x, x, p);
    let xy = fp_mul_raw(x, y, p);
    let y2 = fp_mul_raw(y, y, p);
    let x3 = fp_mul_raw(x2, x, p);
    let x2y = fp_mul_raw(x2, y, p);
    let xy2 = fp_mul_raw(x, y2, p);
    let y3 = fp_mul_raw(y2, y, p);
    let mon = [1, x, y, x2, xy, y2, x3, x2y, xy2, y3];
    let mut acc = 0u64;
    for i in 0..10 {
        acc = fp_add(acc, fp_mul_raw(c[i], mon[i], p), p);
    }
    acc
}

/// Reduce a full 10-monomial `P^2` cubic modulo `y^2 - x^3 - Ax - B` into `U(x) + y V(x)`.
fn reduce_cubic_p2_mod_e(curve: &Curve, c: &[u64; 10], ops: &mut FieldOps) -> (Vec<u64>, Vec<u64>) {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    // y^2 -> x^3 + a x + b
    // x y^2 -> x^4 + a x^2 + b x
    // y^3 -> y(x^3 + a x + b) = x^3 y + a x y + b y
    let u0 = fp_add(c[0], fp_mul(c[5], b, p, ops), p);
    let u1 = fp_add(
        fp_add(c[1], fp_mul(c[5], a, p, ops), p),
        fp_mul(c[8], b, p, ops),
        p,
    );
    let u2 = fp_add(c[3], fp_mul(c[8], a, p, ops), p);
    let u3 = fp_add(c[6], c[5], p);
    let u4 = c[8];
    let v0 = fp_add(c[2], fp_mul(c[9], b, p, ops), p);
    let v1 = fp_add(c[4], fp_mul(c[9], a, p, ops), p);
    let v2 = c[7];
    let v3 = c[9];
    let mut u = vec![u0, u1, u2, u3, u4];
    let mut v = vec![v0, v1, v2, v3];
    poly_trim(&mut u);
    poly_trim(&mut v);
    (u, v)
}

/// Full `8 x 10` `P^2` Cayley-Bacharach uniqueness verification:
/// solves the 2-dim nullspace of cubics through `P_1..P_8`, forms two linearly independent
/// non-`E` cubics `C^(a)` and `C^(b)`, independently extracts `P_9^(a)` and `P_9^(b)`,
/// and checks `nullity == 2 && P_9^(a) == P_9^(b) && C^(a)(P_9) == 0 && C^(b)(P_9) == 0`.
pub fn verify_cayley_bacharach_9pt_uniqueness(
    curve: &Curve,
    pts: &[Point; 8],
    expected_p9: Point,
) -> bool {
    let p = curve.p;
    let mut ops = FieldOps::default();
    let mut mat = Vec::with_capacity(8);
    for &pt in pts {
        let Point::Affine(x, y) = pt else {
            return false;
        };
        let x2 = fp_mul(x, x, p, &mut ops);
        let xy = fp_mul(x, y, p, &mut ops);
        let y2 = fp_mul(y, y, p, &mut ops);
        let x3 = fp_mul(x2, x, p, &mut ops);
        let x2y = fp_mul(x2, y, p, &mut ops);
        let xy2 = fp_mul(x, y2, p, &mut ops);
        let y3 = fp_mul(y2, y, p, &mut ops);
        mat.push(vec![1, x, y, x2, xy, y2, x3, x2y, xy2, y3]);
    }
    let ns = rref_nullspace_fp(mat, 10, p, &mut ops);
    if ns.len() != 2 {
        return false;
    }
    // Find two distinct linear combinations of ns[0], ns[1] that do NOT vanish identically on E
    let mut chosen: Vec<[u64; 10]> = Vec::new();
    let combos: [(u64, u64); 5] = [(1, 0), (0, 1), (1, 1), (1, 2), (2, 1)];
    for &(l0, l1) in &combos {
        let mut c = [0u64; 10];
        for i in 0..10 {
            c[i] = fp_add(
                fp_mul_raw(l0, ns[0][i], p),
                fp_mul_raw(l1, ns[1][i], p),
                p,
            );
        }
        let (u, v) = reduce_cubic_p2_mod_e(curve, &c, &mut ops);
        if !u.is_empty() || !v.is_empty() {
            chosen.push(c);
            if chosen.len() == 2 {
                break;
            }
        }
    }
    if chosen.len() != 2 {
        return false;
    }
    let (ua, va) = reduce_cubic_p2_mod_e(curve, &chosen[0], &mut ops);
    let (ub, vb) = reduce_cubic_p2_mod_e(curve, &chosen[1], &mut ops);
    let (p9a, oka) = extract_one_residual_from_uv(curve, &ua, &va, pts, &mut ops);
    let (p9b, okb) = extract_one_residual_from_uv(curve, &ub, &vb, pts, &mut ops);
    if !oka || !okb || p9a != expected_p9 || p9b != expected_p9 {
        return false;
    }
    if let Point::Affine(_, _) = expected_p9 {
        if eval_cubic_p2(&chosen[0], expected_p9, p) != 0
            || eval_cubic_p2(&chosen[1], expected_p9, p) != 0
        {
            return false;
        }
    }
    true
}

/// 1-parameter plane-curve pencil `F_0 + t F_1 = 0` fixing `3d - 2` points and leaving `2` residual points.
#[derive(Clone, Debug)]
pub struct Pencil {
    pub degree: usize,
    pub fixed_pts: Vec<Point>,
    pub d_poly: Vec<u64>,
    pub u0: Vec<u64>,
    pub v0: Vec<u64>,
    pub u1: Vec<u64>,
    pub v1: Vec<u64>,
    pub q_fixed: Point,
}

pub fn build_pencil_d2(curve: &Curve, pts: &[Point; 4], ops: &mut FieldOps) -> Pencil {
    let p = curve.p;
    let mut mat = Vec::with_capacity(4);
    let mut xs = Vec::with_capacity(4);
    for &pt in pts {
        let Point::Affine(x, y) = pt else {
            panic!("affine only");
        };
        xs.push(x);
        let x2 = fp_mul(x, x, p, ops);
        let xy = fp_mul(x, y, p, ops);
        let y2 = fp_mul(y, y, p, ops);
        mat.push(vec![x2, xy, y2, x, y, 1]);
    }
    let ns = rref_nullspace_fp(mat, 6, p, ops);
    assert_eq!(ns.len(), 2, "Riemann-Roch guarantees nullity == 2 for 4 distinct points in L(6O)");
    let to_uv = |c: &[u64], ops: &mut FieldOps| -> (Vec<u64>, Vec<u64>) {
        let u0 = fp_add(c[5], fp_mul(c[2], curve.b, p, ops), p);
        let u1 = fp_add(c[3], fp_mul(c[2], curve.a, p, ops), p);
        let mut u = vec![u0, u1, c[0], c[2]];
        let mut v = vec![c[4], c[1]];
        poly_trim(&mut u);
        poly_trim(&mut v);
        (u, v)
    };
    let (u0, v0) = to_uv(&ns[0], ops);
    let (u1, v1) = to_uv(&ns[1], ops);
    let d_poly = poly_from_roots(&xs, p, ops);
    let q_fixed = curve.sum_points_raw(pts);
    Pencil {
        degree: 2,
        fixed_pts: pts.to_vec(),
        d_poly,
        u0,
        v0,
        u1,
        v1,
        q_fixed,
    }
}

pub fn build_pencil_d3(curve: &Curve, pts: &[Point; 7], ops: &mut FieldOps) -> Pencil {
    let p = curve.p;
    let mut mat = Vec::with_capacity(7);
    let mut xs = Vec::with_capacity(7);
    for &pt in pts {
        let Point::Affine(x, y) = pt else {
            panic!("affine only");
        };
        xs.push(x);
        let x2 = fp_mul(x, x, p, ops);
        let x3 = fp_mul(x2, x, p, ops);
        let x4 = fp_mul(x3, x, p, ops);
        let xy = fp_mul(x, y, p, ops);
        let x2y = fp_mul(x2, y, p, ops);
        let x3y = fp_mul(x3, y, p, ops);
        mat.push(vec![1, x, x2, x3, x4, y, xy, x2y, x3y]);
    }
    let ns = rref_nullspace_fp(mat, 9, p, ops);
    assert_eq!(ns.len(), 2, "Riemann-Roch guarantees nullity == 2 for 7 distinct points in L(9O)");
    let to_uv = |c: &[u64]| -> (Vec<u64>, Vec<u64>) {
        let mut u = c[0..5].to_vec();
        let mut v = c[5..9].to_vec();
        poly_trim(&mut u);
        poly_trim(&mut v);
        (u, v)
    };
    let (u0, v0) = to_uv(&ns[0]);
    let (u1, v1) = to_uv(&ns[1]);
    let d_poly = poly_from_roots(&xs, p, ops);
    let q_fixed = curve.sum_points_raw(pts);
    Pencil {
        degree: 3,
        fixed_pts: pts.to_vec(),
        d_poly,
        u0,
        v0,
        u1,
        v1,
        q_fixed,
    }
}

fn poly_lin_comb(a: &[u64], t: u64, b: &[u64], p: u64, ops: &mut FieldOps) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for i in 0..n {
        let ai = if i < a.len() { a[i] } else { 0 };
        let bi = if i < b.len() { b[i] } else { 0 };
        out[i] = fp_add(ai, fp_mul(t, bi, p, ops), p);
    }
    poly_trim(&mut out);
    out
}

/// Evaluate pencil at parameter `t in F_p`.
/// Returns `Some((P_a(t), P_b(t)))` when the residual quadratic splits into two affine `F_p` points.
pub fn eval_pencil(
    curve: &Curve,
    pencil: &Pencil,
    t: u64,
    ops: &mut FieldOps,
) -> Option<(Point, Point)> {
    let p = curve.p;
    let ut = poly_lin_comb(&pencil.u0, t, &pencil.u1, p, ops);
    let vt = poly_lin_comb(&pencil.v0, t, &pencil.v1, p, ops);
    let u2 = poly_mul(&ut, &ut, p, ops);
    let v2 = poly_mul(&vt, &vt, p, ops);
    let ec_rhs = [curve.b, curve.a, 0, 1];
    let rhs_v2 = poly_mul(&ec_rhs, &v2, p, ops);
    let res = poly_sub(&u2, &rhs_v2, p);
    let (q, rem) = poly_div_rem_monic(&res, &pencil.d_poly, p, ops);
    debug_assert!(rem.is_empty(), "pencil division remainder must vanish");
    if q.len() != 3 {
        // One or both residual points are Inf (probability O(1/p))
        return None;
    }
    let q0 = q[0];
    let q1 = q[1];
    let q2 = q[2];
    let disc = fp_sub(
        fp_mul(q1, q1, p, ops),
        fp_mul(4, fp_mul(q2, q0, p, ops), p, ops),
        p,
    );
    let sqrt_d = fp_sqrt(disc, p, ops)?;
    let inv_2q2 = fp_inv(fp_add(q2, q2, p), p, ops)?;
    let xa = fp_mul(fp_add(fp_neg(q1, p), sqrt_d, p), inv_2q2, p, ops);
    let xb = fp_mul(fp_sub(fp_neg(q1, p), sqrt_d, p), inv_2q2, p, ops);

    let lift_y = |x: u64, ops: &mut FieldOps| -> Option<u64> {
        let vx = poly_eval(&vt, x, p, ops);
        let ux = poly_eval(&ut, x, p, ops);
        if vx != 0 {
            let inv = fp_inv(vx, p, ops)?;
            Some(fp_mul(fp_neg(ux, p), inv, p, ops))
        } else {
            for &fp in &pencil.fixed_pts {
                if let Point::Affine(xf, yf) = fp {
                    if xf == x {
                        return Some(fp_neg(yf, p));
                    }
                }
            }
            let rhs = curve.rhs(x, ops);
            fp_sqrt(rhs, p, ops)
        }
    };
    let ya = lift_y(xa, ops)?;
    let mut yb = lift_y(xb, ops)?;
    if xa == xb && ya == yb {
        // Check if doubled point 2 P_a == -Q_fixed or vertical pair P_a + (-P_a) = O
        let pa = Point::Affine(xa, ya);
        if curve.add_raw(pa, pa) != curve.neg(pencil.q_fixed) {
            yb = fp_neg(ya, p);
        }
    }
    Some((Point::Affine(xa, ya), Point::Affine(xb, yb)))
}

/// Exact 3rd Semaev summation polynomial `S_3(x1, x2, x3)` on `y^2 = x^3 + A x + B`:
/// `(x1 - x2)^2 x3^2 - 2((x1 + x2)(x1 x2 + A) + 2B) x3 + (x1 x2 - A)^2 - 4B(x1 + x2)`.
pub fn eval_semaev_s3(curve: &Curve, x1: u64, x2: u64, x3: u64) -> u64 {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let diff = fp_sub(x1, x2, p);
    let sum = fp_add(x1, x2, p);
    let prod = fp_mul_raw(x1, x2, p);
    let t2 = fp_mul_raw(fp_mul_raw(diff, diff, p), fp_mul_raw(x3, x3, p), p);
    let mid_inner = fp_add(
        fp_mul_raw(sum, fp_add(prod, a, p), p),
        fp_add(b, b, p),
        p,
    );
    let t1 = fp_mul_raw(2, fp_mul_raw(mid_inner, x3, p), p);
    let pa_sub = fp_sub(prod, a, p);
    let t0 = fp_sub(
        fp_mul_raw(pa_sub, pa_sub, p),
        fp_mul_raw(4, fp_mul_raw(b, sum, p), p),
        p,
    );
    fp_add(fp_sub(t2, t1, p), t0, p)
}

/// Signed factor base `B = { +-P_j : x(P_j) in X_B }` with O(1) array lookup by abscissa `x`.
#[derive(Clone, Debug)]
pub struct FactorBase {
    /// Canonical points `(x, min(y, p-y))`; `points[0]` = canon(G), `points[1]` = canon(Q) when target-seeded.
    pub points: Vec<Point>,
    /// Sign of original G/Q relative to canonical representative (`+1` or `-1`).
    pub g_sign: i8,
    pub q_sign: i8,
    /// `x_to_col[x] = Some(col_idx)` if `x in X_B`, else `None`.
    pub x_to_col: Vec<i32>,
}

impl FactorBase {
    /// Build a factor base of `num_x` distinct abscissas (size `|B| = 2 * num_x`), optionally forcing `G` and `Q` into cols 0, 1.
    pub fn build(
        curve: &Curve,
        num_x: usize,
        seed_gq: Option<(Point, Point)>,
        rng: &mut SplitMix64,
    ) -> Self {
        let mut x_to_col = vec![-1i32; curve.p as usize];
        let mut points = Vec::with_capacity(num_x);
        let mut g_sign = 1i8;
        let mut q_sign = 1i8;

        if let Some((g, q)) = seed_gq {
            let (cg, sg) = curve.canonicalize(g);
            let (cq, sq) = curve.canonicalize(q);
            g_sign = sg;
            q_sign = sq;
            if let Point::Affine(xg, _) = cg {
                x_to_col[xg as usize] = 0;
                points.push(cg);
            }
            if let Point::Affine(xq, _) = cq {
                if x_to_col[xq as usize] < 0 {
                    x_to_col[xq as usize] = 1;
                    points.push(cq);
                }
            }
        }

        let mut ops = FieldOps::default();
        while points.len() < num_x {
            let x = rng.gen_range(curve.p);
            if x_to_col[x as usize] >= 0 {
                continue;
            }
            let rhs = curve.rhs_raw(x);
            if let Some(y) = fp_sqrt(rhs, curve.p, &mut ops) {
                if y == 0 {
                    continue;
                }
                let (cp, _) = curve.canonicalize(Point::Affine(x, y));
                let idx = points.len() as i32;
                x_to_col[x as usize] = idx;
                points.push(cp);
            }
        }

        Self {
            points,
            g_sign,
            q_sign,
            x_to_col,
        }
    }

    pub fn num_cols(&self) -> usize {
        self.points.len()
    }

    pub fn num_points_signed(&self) -> usize {
        2 * self.points.len()
    }

    /// Extend the factor base by `extra_x` fresh abscissas (preserving all existing column indices).
    pub fn extend_by(&mut self, curve: &Curve, extra_x: usize, rng: &mut SplitMix64) {
        let target = (self.points.len() + extra_x).min((curve.order as usize - 1) / 2);
        let mut ops = FieldOps::default();
        while self.points.len() < target {
            let x = rng.gen_range(curve.p);
            if self.x_to_col[x as usize] >= 0 {
                continue;
            }
            let rhs = curve.rhs_raw(x);
            if let Some(y) = fp_sqrt(rhs, curve.p, &mut ops) {
                if y == 0 {
                    continue;
                }
                let (cp, _) = curve.canonicalize(Point::Affine(x, y));
                let idx = self.points.len() as i32;
                self.x_to_col[x as usize] = idx;
                self.points.push(cp);
            }
        }
    }

    /// Lookup point `P` in `B`: returns `Some((col_idx, sign))` where `P = sign * points[col_idx]`.
    #[inline]
    pub fn lookup(&self, pt: Point) -> Option<(usize, i8)> {
        let Point::Affine(x, y) = pt else {
            return None;
        };
        let col = self.x_to_col[x as usize];
        if col < 0 {
            return None;
        }
        let col_u = col as usize;
        if let Point::Affine(_, yc) = self.points[col_u] {
            let s = if y == yc { 1 } else { -1 };
            Some((col_u, s))
        } else {
            None
        }
    }

    /// Sample `k` points from `B` with pairwise distinct abscissas (random sign per point).
    pub fn sample_distinct_x_points(
        &self,
        curve: &Curve,
        k: usize,
        force_col: Option<usize>,
        rng: &mut SplitMix64,
    ) -> (Vec<Point>, Vec<(usize, i8)>) {
        let m = self.points.len();
        let mut chosen_cols = Vec::with_capacity(k);
        if let Some(fc) = force_col {
            chosen_cols.push(fc);
        }
        while chosen_cols.len() < k {
            let c = rng.gen_range(m as u64) as usize;
            if !chosen_cols.contains(&c) {
                chosen_cols.push(c);
            }
        }
        let mut pts = Vec::with_capacity(k);
        let mut entries = Vec::with_capacity(k);
        for c in chosen_cols {
            let sign = if rng.next_u64() & 1 == 0 { 1i8 } else { -1i8 };
            let pt = if sign == 1 {
                self.points[c]
            } else {
                curve.neg(self.points[c])
            };
            pts.push(pt);
            entries.push((c, sign));
        }
        (pts, entries)
    }
}

/// Sparse relation row `sum_j coeff_j * k_j = 0 (mod N)` stored as sorted `(col, coeff_mod_n)`.
pub type SparseRow = Vec<(usize, u64)>;

pub fn make_sparse_row(entries: &[(usize, i8)], order: u64) -> SparseRow {
    let mut map: HashMap<usize, u64> = HashMap::new();
    for &(col, s) in entries {
        let delta = if s >= 0 { 1u64 } else { order - 1 };
        let e = map.entry(col).or_insert(0);
        *e = fp_add(*e, delta, order);
    }
    let mut row: SparseRow = map.into_iter().filter(|&(_, v)| v != 0).collect();
    row.sort_unstable_by_key(|&(c, _)| c);
    // Canonicalize row up to scalar multiple over F_N so R and -R deduplicate cleanly
    if let Some(&(_, first_v)) = row.first() {
        if first_v != 1 {
            if let Some(inv) = fp_inv_raw(first_v, order) {
                for (_, v) in &mut row {
                    *v = fp_mul_raw(*v, inv, order);
                }
            }
        }
    }
    row
}

/// Iterative 2-core pruning on a relation matrix (`num_cols` columns).
/// Optionally protects `protected_cols` (e.g. `[0, 1]` for `G, Q`) from being peeled if degree >= 1?
/// Standard 2-core peels ANY column with degree <= 1 (and its incident row).
#[derive(Clone, Debug)]
pub struct TwoCoreResult {
    pub active_cols: Vec<usize>,
    pub active_rows: Vec<SparseRow>,
    pub col_survival_frac: f64,
    pub row_survival_frac: f64,
}

pub fn prune_two_core(num_cols: usize, rows: &[SparseRow]) -> TwoCoreResult {
    prune_two_core_inner(num_cols, rows, &[])
}

pub fn prune_two_core_preserve(
    num_cols: usize,
    rows: &[SparseRow],
    preserve_deg1: &[usize],
) -> TwoCoreResult {
    prune_two_core_inner(num_cols, rows, preserve_deg1)
}

fn prune_two_core_inner(
    num_cols: usize,
    rows: &[SparseRow],
    preserve_deg1: &[usize],
) -> TwoCoreResult {
    let num_rows = rows.len();
    let mut row_alive = vec![true; num_rows];
    let mut col_alive = vec![true; num_cols];
    let mut col_deg = vec![0usize; num_cols];
    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); num_cols];

    for (ri, row) in rows.iter().enumerate() {
        for &(c, _) in row {
            col_deg[c] += 1;
            col_rows[c].push(ri);
        }
    }

    let can_peel = |c: usize, d: usize| -> bool {
        if preserve_deg1.contains(&c) {
            d == 0
        } else {
            d <= 1
        }
    };

    let mut queue: Vec<usize> = Vec::new();
    for (c, &d) in col_deg.iter().enumerate() {
        if can_peel(c, d) {
            queue.push(c);
        }
    }

    while let Some(c) = queue.pop() {
        if !col_alive[c] {
            continue;
        }
        col_alive[c] = false;
        for &ri in &col_rows[c] {
            if !row_alive[ri] {
                continue;
            }
            row_alive[ri] = false;
            for &(oc, _) in &rows[ri] {
                if col_alive[oc] {
                    col_deg[oc] = col_deg[oc].saturating_sub(1);
                    if can_peel(oc, col_deg[oc]) {
                        queue.push(oc);
                    }
                }
            }
        }
    }

    let mut col_remap = vec![usize::MAX; num_cols];
    let mut active_cols = Vec::new();
    for (c, &alive) in col_alive.iter().enumerate() {
        if alive {
            col_remap[c] = active_cols.len();
            active_cols.push(c);
        }
    }
    let mut active_rows = Vec::new();
    for (ri, &alive) in row_alive.iter().enumerate() {
        if alive {
            let mut r = Vec::with_capacity(rows[ri].len());
            for &(c, v) in &rows[ri] {
                r.push((col_remap[c], v));
            }
            active_rows.push(r);
        }
    }
    let col_survival_frac = if num_cols == 0 {
        0.0
    } else {
        active_cols.len() as f64 / num_cols as f64
    };
    let row_survival_frac = if num_rows == 0 {
        0.0
    } else {
        active_rows.len() as f64 / num_rows as f64
    };
    TwoCoreResult {
        active_cols,
        active_rows,
        col_survival_frac,
        row_survival_frac,
    }
}

/// Exact dense Gaussian elimination over prime `F_N` solving `R * k = 0` with `k[col_g] = 1`.
/// Returns `Some(k_vec)` when rank == `num_cols - 1` (unique solution up to scaling).
pub fn solve_kernel_dense_fn(
    num_cols: usize,
    rows: &[SparseRow],
    col_g: usize,
    order: u64,
    ops: &mut FieldOps,
) -> Option<Vec<u64>> {
    if num_cols < 2 || rows.len() + 1 < num_cols {
        return None;
    }
    let m = num_cols - 1;
    // Build augmented matrix for variables excluding col_g (RHS = -coeff[col_g])
    let mut var_to_orig = Vec::with_capacity(m);
    let mut orig_to_var = vec![usize::MAX; num_cols];
    for (c, slot) in orig_to_var.iter_mut().enumerate().take(num_cols) {
        if c != col_g {
            *slot = var_to_orig.len();
            var_to_orig.push(c);
        }
    }

    let r_count = rows.len();
    let mut mat = vec![vec![0u64; m + 1]; r_count];
    for (ri, row) in rows.iter().enumerate() {
        for &(c, v) in row {
            if c == col_g {
                mat[ri][m] = fp_neg(v, order);
            } else {
                mat[ri][orig_to_var[c]] = v;
            }
        }
    }

    let mut r = 0usize;
    for c in 0..m {
        let mut piv = None;
        for (i, row) in mat.iter().enumerate().skip(r) {
            if row[c] != 0 {
                piv = Some(i);
                break;
            }
        }
        let pi = piv?;
        mat.swap(r, pi);
        let inv = fp_inv(mat[r][c], order, ops)?;
        for val in mat[r].iter_mut().skip(c) {
            if *val != 0 {
                *val = fp_mul(*val, inv, order, ops);
            }
        }
        let piv_row = mat[r].clone();
        for (i, row) in mat.iter_mut().enumerate() {
            if i == r || row[c] == 0 {
                continue;
            }
            let factor = row[c];
            row[c] = 0;
            for j in (c + 1)..=m {
                if piv_row[j] != 0 {
                    let sub = fp_mul(factor, piv_row[j], order, ops);
                    row[j] = fp_sub(row[j], sub, order);
                }
            }
        }
        r += 1;
    }

    let mut k = vec![0u64; num_cols];
    k[col_g] = 1;
    for (vi, &orig_c) in var_to_orig.iter().enumerate() {
        k[orig_c] = mat[vi][m];
    }
    // Verify all rows vanish
    for row in rows {
        let mut acc = 0u64;
        for &(c, v) in row {
            acc = fp_add(acc, fp_mul_raw(v, k[c], order), order);
        }
        if acc != 0 {
            return None;
        }
    }
    Some(k)
}

/// Exact Sparse Lanczos over prime `F_N` solving `R * k = 0` with `k[col_g] = 1`
/// via the symmetric normal equations `(R_1^T D R_1) x = -R_1^T D R_0` with random diagonal `D`.
pub fn solve_kernel_sparse_lanczos_fn(
    num_cols: usize,
    rows: &[SparseRow],
    col_g: usize,
    order: u64,
    rng: &mut SplitMix64,
    ops: &mut FieldOps,
) -> Option<Vec<u64>> {
    if num_cols < 2 || rows.len() + 1 < num_cols {
        return None;
    }
    let m = num_cols - 1;
    let mut var_to_orig = Vec::with_capacity(m);
    let mut orig_to_var = vec![usize::MAX; num_cols];
    for (c, slot) in orig_to_var.iter_mut().enumerate().take(num_cols) {
        if c != col_g {
            *slot = var_to_orig.len();
            var_to_orig.push(c);
        }
    }

    // Split rows into sparse R_1 (on m vars) and rhs_0 = -R_{r, col_g}
    let r_count = rows.len();
    let mut r1_rows: Vec<SparseRow> = Vec::with_capacity(r_count);
    let mut rhs0 = vec![0u64; r_count];
    for (ri, row) in rows.iter().enumerate() {
        let mut r1 = Vec::with_capacity(row.len());
        for &(c, v) in row {
            if c == col_g {
                rhs0[ri] = fp_neg(v, order);
            } else {
                r1.push((orig_to_var[c], v));
            }
        }
        r1_rows.push(r1);
    }

    let apply_a = |v: &[u64], diag: &[u64], ops: &mut FieldOps| -> Vec<u64> {
        let mut tmp = vec![0u64; r_count];
        for (ri, row) in r1_rows.iter().enumerate() {
            let mut s = 0u64;
            for &(c, val) in row {
                s = fp_add(s, fp_mul(val, v[c], order, ops), order);
            }
            tmp[ri] = fp_mul(diag[ri], s, order, ops);
        }
        let mut out = vec![0u64; m];
        for (ri, row) in r1_rows.iter().enumerate() {
            let tr = tmp[ri];
            if tr == 0 {
                continue;
            }
            for &(c, val) in row {
                out[c] = fp_add(out[c], fp_mul(val, tr, order, ops), order);
            }
        }
        out
    };

    let dot = |a: &[u64], b: &[u64], ops: &mut FieldOps| -> u64 {
        let mut acc = 0u64;
        for i in 0..a.len() {
            acc = fp_add(acc, fp_mul(a[i], b[i], order, ops), order);
        }
        acc
    };

    // Up to 6 randomized diagonal retries to avoid rare self-orthogonal vectors
    for _attempt in 0..6 {
        let mut diag = Vec::with_capacity(r_count);
        for _ in 0..r_count {
            diag.push(1 + rng.gen_range(order - 1));
        }
        // b = R_1^T * (diag * rhs0)
        let mut b = vec![0u64; m];
        for (ri, row) in r1_rows.iter().enumerate() {
            if rhs0[ri] == 0 {
                continue;
            }
            let dr = fp_mul(diag[ri], rhs0[ri], order, ops);
            for &(c, val) in row {
                b[c] = fp_add(b[c], fp_mul(val, dr, order, ops), order);
            }
        }

        let mut x = vec![0u64; m];
        let mut w_prev = vec![0u64; m];
        let mut v_prev = vec![0u64; m];
        let mut u_prev = 1u64;
        let mut w_curr = b.clone();
        let mut failed_orth = false;

        for iter in 0..=m {
            if w_curr.iter().all(|&z| z == 0) {
                break;
            }
            let v_curr = apply_a(&w_curr, &diag, ops);
            let u_curr = dot(&w_curr, &v_curr, ops);
            if u_curr == 0 {
                failed_orth = true;
                break;
            }
            let inv_u = fp_inv(u_curr, order, ops)?;
            let wb = dot(&w_curr, &b, ops);
            let step = fp_mul(wb, inv_u, order, ops);
            for i in 0..m {
                x[i] = fp_add(x[i], fp_mul(step, w_curr[i], order, ops), order);
            }
            let vv = dot(&v_curr, &v_curr, ops);
            let c1 = fp_mul(vv, inv_u, order, ops);
            let mut w_next = vec![0u64; m];
            if iter == 0 {
                for i in 0..m {
                    w_next[i] = fp_sub(v_curr[i], fp_mul(c1, w_curr[i], order, ops), order);
                }
            } else {
                let v_cross = dot(&v_curr, &v_prev, ops);
                let inv_u_prev = fp_inv(u_prev, order, ops)?;
                let c2 = fp_mul(v_cross, inv_u_prev, order, ops);
                for i in 0..m {
                    let s1 = fp_mul(c1, w_curr[i], order, ops);
                    let s2 = fp_mul(c2, w_prev[i], order, ops);
                    w_next[i] = fp_sub(fp_sub(v_curr[i], s1, order), s2, order);
                }
            }
            w_prev = w_curr;
            v_prev = v_curr;
            u_prev = u_curr;
            w_curr = w_next;
        }

        if failed_orth {
            continue;
        }
        let mut k = vec![0u64; num_cols];
        k[col_g] = 1;
        for (vi, &orig_c) in var_to_orig.iter().enumerate() {
            k[orig_c] = x[vi];
        }
        let mut ok = true;
        for row in rows {
            let mut acc = 0u64;
            for &(c, v) in row {
                acc = fp_add(acc, fp_mul_raw(v, k[c], order), order);
            }
            if acc != 0 {
                ok = false;
                break;
            }
        }
        if ok {
            return Some(k);
        }
    }
    None
}

/// Dispatch exact `F_N` kernel solver: dense GE for small cores (`<= 180`), Sparse Lanczos for larger cores.
pub fn solve_kernel_auto_fn(
    num_cols: usize,
    rows: &[SparseRow],
    col_g: usize,
    order: u64,
    rng: &mut SplitMix64,
    ops: &mut FieldOps,
) -> Option<Vec<u64>> {
    if num_cols <= 180 {
        solve_kernel_dense_fn(num_cols, rows, col_g, order, ops)
    } else {
        solve_kernel_sparse_lanczos_fn(num_cols, rows, col_g, order, rng, ops)
            .or_else(|| solve_kernel_dense_fn(num_cols, rows, col_g, order, ops))
    }
}

/// Result of an end-to-end plane-curve IC ECDLP solve.
#[derive(Clone, Debug)]
pub struct IcSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub fb_cols: usize,
    pub core_cols: usize,
    pub trials: u64,
    pub relations: usize,
    pub harvest_ops: FieldOps,
    pub la_ops: FieldOps,
    pub total_ops: FieldOps,
    pub peak_bytes: usize,
}

/// Harvest geometric plane-curve relations of degree `d in {1, 2, 3}` on cold `(curve, G, Q)`
/// and solve the exact `F_N` linear system to recover `k_rec` with `[k_rec]G == Q`.
pub fn solve_ecdlp_plane_curve_ic(
    curve: &Curve,
    g: Point,
    q: Point,
    degree: usize,
    fb_cols: usize,
    rng: &mut SplitMix64,
) -> IcSolveResult {
    let mut harvest_ops = FieldOps::default();
    let mut la_ops = FieldOps::default();

    // Handle trivial Q == +-G directly if it happens to collide in FB build
    if g == q {
        return IcSolveResult {
            k_rec: 1,
            verified: true,
            fb_cols,
            core_cols: 1,
            trials: 0,
            relations: 0,
            harvest_ops,
            la_ops,
            total_ops: FieldOps::default(),
            peak_bytes: fb_cols * 24,
        };
    }
    if curve.neg(g) == q {
        return IcSolveResult {
            k_rec: curve.order - 1,
            verified: true,
            fb_cols,
            core_cols: 1,
            trials: 0,
            relations: 0,
            harvest_ops,
            la_ops,
            total_ops: FieldOps::default(),
            peak_bytes: fb_cols * 24,
        };
    }

    let mut fb = FactorBase::build(curve, fb_cols, Some((g, q)), rng);
    let k_in = 3 * degree - 1;
    let mut rows: Vec<SparseRow> = Vec::new();
    let mut seen_rows: HashSet<SparseRow> = HashSet::new();
    let mut trials = 0u64;
    let mut stalled_trials = 0u64;
    let mut col_hits = vec![0usize; fb.num_cols()];

    let mut check_interval = (fb_cols / 10).max(4);
    let mut next_solve_check = if degree == 1 {
        (fb_cols * 88 / 100).max(12)
    } else {
        fb_cols + 4
    };

    let (k_rec, verified, core_cols_final) = loop {
        // Ensure G (col 0) and Q (col 1) are guaranteed to participate in the core
        let force_col = if col_hits[0] < 2 && trials.is_multiple_of(8) {
            Some(0)
        } else if col_hits[1] < 2 && trials % 8 == 4 {
            Some(1)
        } else {
            None
        };
        let (pts, mut entries) = fb.sample_distinct_x_points(curve, k_in, force_col, rng);
        trials += 1;
        stalled_trials += 1;

        let p_res = match degree {
            1 => interp_d1_line(curve, pts[0], pts[1], &mut harvest_ops),
            2 => {
                let arr: [Point; 5] = [pts[0], pts[1], pts[2], pts[3], pts[4]];
                let (p6, _, ok) = interp_d2_conic(curve, &arr, &mut harvest_ops);
                debug_assert!(ok);
                p6
            }
            3 => {
                let arr: [Point; 8] = [
                    pts[0], pts[1], pts[2], pts[3], pts[4], pts[5], pts[6], pts[7],
                ];
                let (p9, _, ok) = interp_d3_cubic(curve, &arr, &mut harvest_ops);
                debug_assert!(ok);
                p9
            }
            _ => unreachable!("degree must be 1, 2, or 3"),
        };

        let mut added_row = false;
        if let Some((col_r, sign_r)) = fb.lookup(p_res) {
            entries.push((col_r, sign_r));
            let row = make_sparse_row(&entries, curve.order);
            if !row.is_empty() && seen_rows.insert(row.clone()) {
                for &(c, _) in &row {
                    col_hits[c] += 1;
                }
                rows.push(row);
                stalled_trials = 0;
                added_row = true;
            }
        }

        // If d=1 factor base saturates before reaching full rank, expand FB by +25%
        let stall_limit = ((curve.order / (fb.num_cols().max(1) as u64)) * 20).max(4000);
        let should_check = added_row && rows.len() >= next_solve_check && col_hits[0] >= 1 && col_hits[1] >= 1;
        let saturated = stalled_trials >= stall_limit;

        if should_check || saturated {
            if col_hits[0] >= 1 && col_hits[1] >= 1 {
                let core = prune_two_core_preserve(fb.num_cols(), &rows, &[0, 1]);
                let pos_g = core.active_cols.iter().position(|&c| c == 0);
                let pos_q = core.active_cols.iter().position(|&c| c == 1);
                if let (Some(pg), Some(pq)) = (pos_g, pos_q) {
                    if core.active_rows.len() >= core.active_cols.len() {
                        if let Some(k_vec) = solve_kernel_auto_fn(
                            core.active_cols.len(),
                            &core.active_rows,
                            pg,
                            curve.order,
                            rng,
                            &mut la_ops,
                        ) {
                            let raw_k = k_vec[pq];
                            let cand = if fb.g_sign == fb.q_sign {
                                raw_k
                            } else {
                                fp_neg(raw_k, curve.order)
                            };
                            if curve.scalar_mul_raw(g, cand) == q {
                                break (cand, true, core.active_cols.len());
                            }
                        }
                    }
                }
            }
            if saturated {
                let extra = (fb.num_cols() / 4).max(8);
                fb.extend_by(curve, extra, rng);
                col_hits.resize(fb.num_cols(), 0);
                stalled_trials = 0;
                next_solve_check = rows.len() + 4;
            } else {
                next_solve_check = rows.len() + check_interval;
                check_interval = (check_interval * 5 / 4).min((fb.num_cols() / 4).max(8));
            }
        }
    };

    let mut total_ops = harvest_ops;
    total_ops.add_assign(la_ops);
    let final_fb_cols = fb.num_cols();
    let peak_bytes = fb.x_to_col.len() * 4 + fb.points.len() * 24 + rows.len() * (3 * degree * 16);
    IcSolveResult {
        k_rec,
        verified,
        fb_cols: final_fb_cols,
        core_cols: core_cols_final,
        trials,
        relations: rows.len(),
        harvest_ops,
        la_ops,
        total_ops,
        peak_bytes,
    }
}

/// Result of `pollard_rho_w16_neg` (W = 16 memoryless 2-cycle-free `<-1>`-negation walk + Brent).
#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub ops: FieldOps,
    pub peak_bytes: usize,
}

/// Memoryless `2`-cycle-free Teske `W = 16` adding walk with `<-1>` negation-map equivalence
/// and Brent cycle detection (`O(1)` RAM).
pub fn solve_ecdlp_pollard_rho_w16_neg(
    curve: &Curve,
    g: Point,
    q: Point,
    rng: &mut SplitMix64,
) -> RhoSolveResult {
    const W: usize = 16;
    let mut ops = FieldOps::default();
    let order = curve.order;
    let mut steps = 0u64;

    // Precompute W = 16 adding multipliers R_h = u_h G + v_h Q
    let mut u_tab = [0u64; W];
    let mut v_tab = [0u64; W];
    let mut r_tab = [Point::Inf; W];
    for h in 0..W {
        let u = 1 + rng.gen_range(order - 1);
        let v = 1 + rng.gen_range(order - 1);
        u_tab[h] = u;
        v_tab[h] = v;
        let ug = curve.scalar_mul_raw(g, u);
        let vq = curve.scalar_mul_raw(q, v);
        r_tab[h] = curve.add_raw(ug, vq);
    }

    // Pure memoryless step function f(P, a, b) with canonical <-1> negation.
    // On sign flip (ny > p - ny), apply a doubling escape 2*T before canonicalization so
    // any cycle with k >= 1 sign flips carries scalar factor +-2^k != +-1 (mod N),
    // eliminating fruitless 2-cycles, 4-cycles, and short additive loops while staying O(1) RAM.
    let step_fn = |pt: Point, a: u64, b: u64, ops: &mut FieldOps| -> (Point, u64, u64) {
        let base_h = match pt {
            Point::Inf => 0usize,
            Point::Affine(x, _) => (x as usize) % W,
        };
        let next_raw = curve.add(pt, r_tab[base_h], ops);
        let na = fp_add(a, u_tab[base_h], order);
        let nb = fp_add(b, v_tab[base_h], order);
        match next_raw {
            Point::Inf => (Point::Inf, na, nb),
            Point::Affine(nx, ny) => {
                let neg_y = fp_neg(ny, curve.p);
                if ny <= neg_y {
                    (Point::Affine(nx, ny), na, nb)
                } else {
                    let dbl = curve.add(next_raw, next_raw, ops);
                    let da = fp_add(na, na, order);
                    let db = fp_add(nb, nb, order);
                    let (cp, s) = curve.canonicalize(dbl);
                    if s == 1 {
                        (cp, da, db)
                    } else {
                        (cp, fp_neg(da, order), fp_neg(db, order))
                    }
                }
            }
        }
    };

    // O(1) memory footprint: W=16 table (W * 40 bytes) + tortoise/hare state (~128 bytes) = 768 B
    let peak_bytes = W * 40 + 128;

    loop {
        let a0 = 1 + rng.gen_range(order - 1);
        let b0 = 1 + rng.gen_range(order - 1);
        let p0_raw = curve.add_raw(curve.scalar_mul_raw(g, a0), curve.scalar_mul_raw(q, b0));
        let (p0, s0) = curve.canonicalize(p0_raw);
        let (mut ta, mut tb) = if s0 == 1 {
            (a0, b0)
        } else {
            (fp_neg(a0, order), fp_neg(b0, order))
        };
        let mut tort = p0;

        let (mut hare, mut ha, mut hb) = step_fn(tort, ta, tb, &mut ops);
        steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        while tort != hare {
            if power == lam {
                tort = hare;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let next = step_fn(hare, ha, hb, &mut ops);
            hare = next.0;
            ha = next.1;
            hb = next.2;
            steps += 1;
            lam += 1;
        }

        // Collision: ta*G + tb*Q == +- (ha*G + hb*Q); canonicalized so same sign
        let da = fp_sub(ta, ha, order);
        let db = fp_sub(hb, tb, order);
        if db != 0 {
            if let Some(inv_db) = fp_inv(db, order, &mut ops) {
                let cand = fp_mul(da, inv_db, order, &mut ops);
                if curve.scalar_mul_raw(g, cand) == q {
                    return RhoSolveResult {
                        k_rec: cand,
                        verified: true,
                        steps,
                        ops,
                        peak_bytes,
                    };
                }
            }
        }
        // Check opposite sign as fallback
        let da2 = fp_add(ta, ha, order);
        let db2 = fp_neg(fp_add(tb, hb, order), order);
        if db2 != 0 {
            if let Some(inv_db2) = fp_inv(db2, order, &mut ops) {
                let cand = fp_mul(da2, inv_db2, order, &mut ops);
                if curve.scalar_mul_raw(g, cand) == q {
                    return RhoSolveResult {
                        k_rec: cand,
                        verified: true,
                        steps,
                        ops,
                        peak_bytes,
                    };
                }
            }
        }
    }
}

/// OLS log-log regression with deterministic bootstrap 95% confidence interval.
#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci_low: f64,
    pub ci_high: f64,
}

fn ols_raw(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let r2 = if sxx > 0.0 && syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        0.0
    };
    (slope, intercept, r2)
}

pub fn fit_ols_bootstrap(
    xs: &[f64],
    ys: &[f64],
    resamples: usize,
    rng: &mut SplitMix64,
) -> OlsFit {
    let (slope, intercept, r2) = ols_raw(xs, ys);
    let n = xs.len();
    let mut boot_slopes = Vec::with_capacity(resamples);
    let mut bx = vec![0.0; n];
    let mut by = vec![0.0; n];
    for _ in 0..resamples {
        for i in 0..n {
            let idx = rng.gen_range(n as u64) as usize;
            bx[i] = xs[idx];
            by[i] = ys[idx];
        }
        let (bs, _, _) = ols_raw(&bx, &by);
        boot_slopes.push(bs);
    }
    boot_slopes.sort_by(|a, b| a.total_cmp(b));
    let lo_idx = ((resamples as f64) * 0.025).floor() as usize;
    let hi_idx = (((resamples as f64) * 0.975).ceil() as usize).min(resamples - 1);
    OlsFit {
        slope,
        intercept,
        r2,
        ci_low: boot_slopes[lo_idx],
        ci_high: boot_slopes[hi_idx],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_plane_curve_interpolation_d1_d2_d3_and_cb_uniqueness() {
        let mut rng = SplitMix64::new(42);
        let (curve, g) = sample_prime_order_curve(13, &mut rng);
        let fb = FactorBase::build(&curve, 64, Some((g, curve.scalar_mul_raw(g, 137))), &mut rng);
        let mut ops = FieldOps::default();

        // d = 1
        for _ in 0..30 {
            let (pts, _) = fb.sample_distinct_x_points(&curve, 2, None, &mut rng);
            let p3 = interp_d1_line(&curve, pts[0], pts[1], &mut ops);
            assert!(curve.is_on_curve(p3));
            assert_eq!(curve.sum_points_raw(&[pts[0], pts[1], p3]), Point::Inf);
        }

        // d = 2
        for _ in 0..30 {
            let (pts, _) = fb.sample_distinct_x_points(&curve, 5, None, &mut rng);
            let arr: [Point; 5] = [pts[0], pts[1], pts[2], pts[3], pts[4]];
            let (p6, coeffs, ok) = interp_d2_conic(&curve, &arr, &mut ops);
            assert!(ok);
            assert!(curve.is_on_curve(p6));
            if let Point::Affine(_, _) = p6 {
                assert_eq!(eval_conic_p2(&coeffs, p6, curve.p), 0);
            }
            let mut all = pts.clone();
            all.push(p6);
            assert_eq!(curve.sum_points_raw(&all), Point::Inf);
        }

        // d = 3 + Cayley-Bacharach 9-point uniqueness
        for _ in 0..20 {
            let (pts, _) = fb.sample_distinct_x_points(&curve, 8, None, &mut rng);
            let arr: [Point; 8] = [
                pts[0], pts[1], pts[2], pts[3], pts[4], pts[5], pts[6], pts[7],
            ];
            let (p9, _, ok) = interp_d3_cubic(&curve, &arr, &mut ops);
            assert!(ok);
            assert!(curve.is_on_curve(p9));
            let mut all = pts.clone();
            all.push(p9);
            assert_eq!(curve.sum_points_raw(&all), Point::Inf);
            assert!(verify_cayley_bacharach_9pt_uniqueness(&curve, &arr, p9));
        }
    }

    #[test]
    fn test_pencil_s3_equivalence_d2_and_d3() {
        let mut rng = SplitMix64::new(99);
        let (curve, g) = sample_prime_order_curve(13, &mut rng);
        let fb = FactorBase::build(&curve, 64, Some((g, curve.scalar_mul_raw(g, 77))), &mut rng);
        let mut ops = FieldOps::default();

        let (pts4, _) = fb.sample_distinct_x_points(&curve, 4, None, &mut rng);
        let p2 = build_pencil_d2(&curve, &[pts4[0], pts4[1], pts4[2], pts4[3]], &mut ops);
        let (pts7, _) = fb.sample_distinct_x_points(&curve, 7, None, &mut rng);
        let p3 = build_pencil_d3(
            &curve,
            &[
                pts7[0], pts7[1], pts7[2], pts7[3], pts7[4], pts7[5], pts7[6],
            ],
            &mut ops,
        );

        for pencil in [&p2, &p3] {
            let mut checked = 0;
            for t in 1..200u64 {
                if let Some((pa, pb)) = eval_pencil(&curve, pencil, t, &mut ops) {
                    assert!(curve.is_on_curve(pa));
                    assert!(curve.is_on_curve(pb));
                    assert_eq!(curve.add_raw(pa, pb), curve.neg(pencil.q_fixed));
                    if let (Point::Affine(xa, _), Point::Affine(xb, _), Point::Affine(xs, _)) =
                        (pa, pb, pencil.q_fixed)
                    {
                        assert_eq!(eval_semaev_s3(&curve, xa, xb, xs), 0);
                        checked += 1;
                    }
                }
            }
            assert!(checked >= 40);
        }
    }

    #[test]
    fn test_sparse_lanczos_matches_dense_ge() {
        let mut rng = SplitMix64::new(777);
        let order = 65521u64;
        let m = 40usize;
        let mut true_k = vec![1u64; m];
        for v in true_k.iter_mut().skip(1) {
            *v = 1 + rng.gen_range(order - 1);
        }
        // Create m + 12 sparse rows of weight 4 orthogonal to true_k, covering every column
        let mut rows = Vec::new();
        for ri in 0..(m + 12) {
            let mut cols = Vec::new();
            if ri < m {
                cols.push(ri);
            }
            while cols.len() < 4 {
                let c = rng.gen_range(m as u64) as usize;
                if !cols.contains(&c) {
                    cols.push(c);
                }
            }
            let c0 = 1 + rng.gen_range(order - 1);
            let c1 = 1 + rng.gen_range(order - 1);
            let c2 = 1 + rng.gen_range(order - 1);
            let sum3 = fp_add(
                fp_add(
                    fp_mul_raw(c0, true_k[cols[0]], order),
                    fp_mul_raw(c1, true_k[cols[1]], order),
                    order,
                ),
                fp_mul_raw(c2, true_k[cols[2]], order),
                order,
            );
            let c3 = fp_mul_raw(
                fp_neg(sum3, order),
                fp_inv_raw(true_k[cols[3]], order).unwrap(),
                order,
            );
            let mut row = vec![(cols[0], c0), (cols[1], c1), (cols[2], c2), (cols[3], c3)];
            row.sort_unstable_by_key(|&(c, _)| c);
            rows.push(row);
        }
        let mut ops1 = FieldOps::default();
        let mut ops2 = FieldOps::default();
        let k_dense = solve_kernel_dense_fn(m, &rows, 0, order, &mut ops1).unwrap();
        let k_lanc = solve_kernel_sparse_lanczos_fn(m, &rows, 0, order, &mut rng, &mut ops2).unwrap();
        assert_eq!(k_dense, true_k);
        assert_eq!(k_lanc, true_k);
    }

    #[test]
    fn test_ecdlp_solvers_end_to_end_10b() {
        let mut rng = SplitMix64::new(2026);
        let (curve, g) = sample_prime_order_curve(10, &mut rng);
        let k_secret = 2 + rng.gen_range(curve.order - 3);
        let q = curve.scalar_mul_raw(g, k_secret);

        let r_rho = solve_ecdlp_pollard_rho_w16_neg(&curve, g, q, &mut rng);
        assert!(r_rho.verified && r_rho.k_rec == k_secret);

        for d in [1usize, 2, 3] {
            let fb_cols = (curve.order as usize / 8).max(28);
            let res = solve_ecdlp_plane_curve_ic(&curve, g, q, d, fb_cols, &mut rng);
            assert!(res.verified && res.k_rec == k_secret);
        }
    }
}
