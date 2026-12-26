#![forbid(unsafe_code)]

//! Wave 55B (`PRIME-ECLCG-DUALEC-BARRIER-20261225`):
//! Zero-dependency prime-field `EC-LCG` Riemann-Roch / `S_3` LLL state recovery,
//! translation-invariant ECDLP trajectory lattice & mutual-information audit,
//! and `Dual_EC_DRBG` trapdoor equivalence vs Pollard-rho / state-exhaustion audit.

use std::collections::HashMap;

// ============================================================================
// 1. Deterministic PRNG (splitmix64-v1)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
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
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn gen_range_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        assert!(lo <= hi);
        lo + self.gen_range(hi - lo + 1)
    }
}

// ============================================================================
// 2. Exact Prime-Field & Number-Theoretic Primitives (u64 / u128 / i128)
// ============================================================================

pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) + u128::from(b)) % u128::from(p)) as u64
}

pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc: u64 = 1;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a);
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
        t += i128::from(m);
    }
    Some(t as u64)
}

/// Deterministic Miller-Rabin primality test for all u64.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &sp in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    // Deterministic bases for all 64-bit integers.
    let bases = [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    'outer: for &a in &bases {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks modular square root modulo odd prime p.
pub fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = pow_mod(n, (p + 1) >> 2, p);
        return Some(r);
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, (q + 1) >> 1, p);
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

// ============================================================================
// 3. Prime-Order Elliptic Curve E(F_p): y^2 = x^3 + a*x + b
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub bits: u32,
    pub gen: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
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
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Infinity;
                    }
                    let x1_sq = mul_mod(x1, x1, self.p);
                    let num = add_mod(mul_mod(3, x1_sq, self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let inv = match inv_mod(den, self.p) {
                        Some(v) => v,
                        None => return Point::Infinity,
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let lam2 = mul_mod(lam, lam, self.p);
                    let x3 = sub_mod(sub_mod(lam2, x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let inv = match inv_mod(den, self.p) {
                        Some(v) => v,
                        None => return Point::Infinity,
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let lam2 = mul_mod(lam, lam, self.p);
                    let x3 = sub_mod(sub_mod(lam2, x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn sub(&self, p1: Point, p2: Point) -> Point {
        self.add(p1, self.neg(p2))
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Evaluates Semaev's 3rd summation polynomial S_3(x0, x1, x2) mod p.
    pub fn semaev_s3(&self, x0: u64, x1: u64, x2: u64) -> u64 {
        let p = self.p;
        let d = sub_mod(x0, x1, p);
        let d2 = mul_mod(d, d, p);
        let z2 = mul_mod(x2, x2, p);
        let t1 = mul_mod(d2, z2, p);

        let s01 = add_mod(x0, x1, p);
        let p01 = mul_mod(x0, x1, p);
        let inner = add_mod(
            mul_mod(s01, add_mod(p01, self.a, p), p),
            mul_mod(2, self.b, p),
            p,
        );
        let t2 = mul_mod(2, mul_mod(inner, x2, p), p);

        let p01_sub_a = sub_mod(p01, self.a, p);
        let t3 = sub_mod(
            mul_mod(p01_sub_a, p01_sub_a, p),
            mul_mod(mul_mod(4, self.b, p), s01, p),
            p,
        );
        add_mod(sub_mod(t1, t2, p), t3, p)
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        for _ in 0..10_000 {
            let x = rng.gen_range(self.p);
            let x2 = mul_mod(x, x, self.p);
            let rhs = add_mod(
                add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = sqrt_mod(rhs, self.p) {
                let y_chosen = if (rng.next_u64() & 1) == 0 || y == 0 {
                    y
                } else {
                    self.p - y
                };
                return Point::Affine(x, y_chosen);
            }
        }
        panic!("failed to sample point on curve");
    }
}

/// Fast Hasse-interval BSGS prime-order tester for curves over p >= 64.
/// Returns `Some(N)` if `N = #E(F_p)` is strictly prime (guaranteed by Hasse bound 2N > p+1+2*sqrt(p)).
fn find_prime_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    let tmp = Curve {
        p,
        a,
        b,
        order: 0,
        bits: 64 - p.leading_zeros(),
        gen: Point::Infinity,
    };
    let pt = tmp.random_point(rng);
    if pt == Point::Infinity {
        return None;
    }
    let hasse = ((2.0 * (p as f64).sqrt()).ceil() as u64) + 2;
    let m = ((2.0 * (hasse as f64).sqrt()).ceil() as u64).max(4);

    // Baby steps: j*pt for j in 0..m
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Infinity;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = tmp.add(cur, pt);
    }
    let step = cur; // m * pt
    let neg_step = tmp.neg(step);
    let base = tmp.scalar_mul(p + 1, pt);

    // Giant steps: base +/- k * (m * pt) = j * pt => order divides (p + 1 +/- k*m - j)
    let max_k = (hasse / m) + 2;
    let mut cand_orders: Vec<u64> = Vec::new();
    let mut pos = base;
    let mut neg_pos = base;
    for k in 0..=max_k {
        if let Some(&j) = baby.get(&pos) {
            let n = (p + 1) + k * m - j;
            if n > 3 && n >= (p + 1).saturating_sub(hasse) && n <= p + 1 + hasse {
                cand_orders.push(n);
            }
        }
        if k > 0 {
            if let Some(&j) = baby.get(&neg_pos) {
                let km_plus_j = k * m + j;
                if p + 1 > km_plus_j {
                    let n = (p + 1) - km_plus_j;
                    if n > 3 && n >= (p + 1).saturating_sub(hasse) && n <= p + 1 + hasse {
                        cand_orders.push(n);
                    }
                }
            }
        }
        pos = tmp.add(pos, step);
        neg_pos = tmp.add(neg_pos, neg_step);
    }

    for n in cand_orders {
        if !is_prime_u64(n) {
            continue;
        }
        // Check exact annihilation on pt and 2 additional random points (for p >= 37,
        // any prime N in the Hasse interval dividing #E(F_p) forces #E(F_p) == N identically).
        if tmp.scalar_mul(n, pt) != Point::Infinity {
            continue;
        }
        let mut ok = true;
        for _ in 0..2 {
            let q = tmp.random_point(rng);
            if tmp.scalar_mul(n, q) != Point::Infinity {
                ok = false;
                break;
            }
        }
        if ok {
            return Some((n, pt));
        }
    }
    None
}

pub fn random_prime_of_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    assert!((8..=34).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let mask = (1u64 << bits) - 1;
    for _ in 0..100_000 {
        let cand = (rng.next_u64() & mask) | lo | 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
    panic!("failed to sample prime of {} bits", bits);
}

pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    for _ in 0..5000 {
        let p = random_prime_of_bits(bits, rng);
        for _ in 0..200 {
            let a = rng.gen_range_inclusive(1, p - 1);
            let b = rng.gen_range_inclusive(1, p - 1);
            // Discriminant 4a^3 + 27b^2 != 0 mod p
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            if let Some((order, gen)) = find_prime_order_bsgs(p, a, b, rng) {
                // Ensure prime order has same bit-length window and nontrivial generator
                if order != p && gen != Point::Infinity {
                    return Curve {
                        p,
                        a,
                        b,
                        order,
                        bits,
                        gen,
                    };
                }
            }
        }
    }
    panic!("failed to generate prime-order curve of {} bits", bits);
}

// ============================================================================
// 4. Modular Linear Algebra & Exact i128 LLL Reduction
// ============================================================================

/// Compute RREF over F_p and return (rref_matrix, pivot_cols).
pub fn rref_mod_p(mut mat: Vec<Vec<u64>>, p: u64) -> (Vec<Vec<u64>>, Vec<usize>) {
    if mat.is_empty() {
        return (mat, Vec::new());
    }
    let m = mat.len();
    let n = mat[0].len();
    let mut pivs = Vec::new();
    let mut rk = 0usize;
    for c in 0..n {
        let mut piv = None;
        for (r, row) in mat.iter().enumerate().take(m).skip(rk) {
            if row[c] % p != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(pr) = piv else {
            continue;
        };
        mat.swap(rk, pr);
        let inv = inv_mod(mat[rk][c], p).expect("nonzero pivot must be invertible mod prime p");
        for v in &mut mat[rk] {
            *v = mul_mod(*v, inv, p);
        }
        for r in 0..m {
            if r != rk && mat[r][c] != 0 {
                let factor = mat[r][c];
                let piv_row = mat[rk].clone();
                for (dst, &pv) in mat[r].iter_mut().zip(piv_row.iter()) {
                    let sub = mul_mod(factor, pv, p);
                    *dst = sub_mod(*dst, sub, p);
                }
            }
        }
        pivs.push(c);
        rk += 1;
        if rk == m {
            break;
        }
    }
    (mat, pivs)
}

/// Compute exact right-nullspace basis of `mat` over F_p.
pub fn nullspace_mod_p(mat: Vec<Vec<u64>>, p: u64) -> Vec<Vec<u64>> {
    let n = mat[0].len();
    let (rref, pivs) = rref_mod_p(mat, p);
    let mut is_piv = vec![false; n];
    for &c in &pivs {
        is_piv[c] = true;
    }
    let mut basis = Vec::new();
    for fc in 0..n {
        if is_piv[fc] {
            continue;
        }
        let mut vec = vec![0u64; n];
        vec[fc] = 1;
        for (i, &pc) in pivs.iter().enumerate() {
            vec[pc] = sub_mod(0, rref[i][fc], p);
        }
        basis.push(vec);
    }
    basis
}

fn gram_schmidt_f64(basis: &[Vec<i128>]) -> (Vec<Vec<f64>>, Vec<Vec<f64>>, Vec<f64>) {
    let n = basis.len();
    let d = basis[0].len();
    let mut bs = vec![vec![0.0f64; d]; n];
    let mut mu = vec![vec![0.0f64; n]; n];
    let mut bnorm = vec![0.0f64; n];
    for i in 0..n {
        let mut v: Vec<f64> = basis[i].iter().map(|&x| x as f64).collect();
        for j in 0..i {
            if bnorm[j] > 1e-30 {
                let mut dot = 0.0f64;
                for k in 0..d {
                    dot += v[k] * bs[j][k];
                }
                let mij = dot / bnorm[j];
                mu[i][j] = mij;
                for k in 0..d {
                    v[k] -= mij * bs[j][k];
                }
            }
        }
        let mut nrm = 0.0f64;
        for &val in &v {
            nrm += val * val;
        }
        bs[i] = v;
        bnorm[i] = nrm;
    }
    (bs, mu, bnorm)
}

/// Exact i128 row-operation LLL lattice reduction with f64 Gram-Schmidt and strict step cap.
pub fn lll_reduce(mut basis: Vec<Vec<i128>>, delta: f64, max_steps: usize) -> Vec<Vec<i128>> {
    let n = basis.len();
    if n <= 1 {
        return basis;
    }
    let d = basis[0].len();
    let (_, mut mu, mut bnorm) = gram_schmidt_f64(&basis);
    let mut k = 1usize;
    let mut steps = 0usize;
    while k < n && steps < max_steps {
        steps += 1;
        for j in (0..k).rev() {
            // Up to 3 corrective passes when |mu| is huge (ensures exact reduction despite f64 mantissa)
            for _ in 0..3 {
                if mu[k][j].abs() <= 0.500_001 {
                    break;
                }
                let q = mu[k][j].round() as i128;
                if q == 0 {
                    break;
                }
                let mut overflowed = false;
                let mut cand = vec![0i128; d];
                for c in 0..d {
                    match q
                        .checked_mul(basis[j][c])
                        .and_then(|prod| basis[k][c].checked_sub(prod))
                    {
                        Some(val) => cand[c] = val,
                        None => {
                            overflowed = true;
                            break;
                        }
                    }
                }
                if overflowed {
                    break;
                }
                basis[k] = cand;
                let (_, new_mu, new_bnorm) = gram_schmidt_f64(&basis);
                mu = new_mu;
                bnorm = new_bnorm;
            }
        }
        if bnorm[k] >= (delta - mu[k][k - 1] * mu[k][k - 1]) * bnorm[k - 1] {
            k += 1;
        } else {
            basis.swap(k, k - 1);
            let (_, new_mu, new_bnorm) = gram_schmidt_f64(&basis);
            mu = new_mu;
            bnorm = new_bnorm;
            if k > 1 {
                k -= 1;
            }
        }
    }
    // Sort reduced basis by Euclidean norm ascending so index 0 is the shortest reduced vector.
    basis.sort_by(|a, b| {
        let na: f64 = a.iter().map(|&x| (x as f64) * (x as f64)).sum();
        let nb: f64 = b.iter().map(|&x| (x as f64) * (x as f64)).sum();
        na.total_cmp(&nb)
    });
    basis
}

pub fn vec_norm_l2(v: &[i128]) -> f64 {
    v.iter().map(|&x| (x as f64) * (x as f64)).sum::<f64>().sqrt()
}

// ============================================================================
// 5. Panel 1A: Live EC-LCG Riemann-Roch / S_3 Multilinear LLL State Recovery
// ============================================================================

/// The 15 multilinear monomial masks of degree <= 3 over 4 consecutive outputs (x0, x1, x2, x3).
pub const RR_MASKS: [u8; 15] = [0, 1, 2, 4, 8, 3, 5, 9, 6, 10, 12, 7, 11, 13, 14];

fn eval_rr_monomials(xs: &[u64; 4], p: u64) -> Vec<u64> {
    let mut out = Vec::with_capacity(15);
    for &mask in &RR_MASKS {
        let mut prod = 1u64;
        for (i, &xi) in xs.iter().enumerate() {
            if ((mask >> i) & 1) == 1 {
                prod = mul_mod(prod, xi, p);
            }
        }
        out.push(prod);
    }
    out
}

/// Extract the exact 7-dimensional universal Riemann-Roch nullspace of degree <= 3
/// multilinear relations among (x(P), x(P+G), x(P+2G), x(P+3G)) using ONLY public (E, G).
pub fn compute_eclcg_rr_nullspace(curve: &Curve, rng: &mut SplitMix64) -> Vec<Vec<u64>> {
    let g = curve.gen;
    let mut rows = Vec::with_capacity(24);
    for _ in 0..200 {
        let k = rng.gen_range_inclusive(5, curve.order - 6);
        let p0 = curve.scalar_mul(k, g);
        let p1 = curve.add(p0, g);
        let p2 = curve.add(p1, g);
        let p3 = curve.add(p2, g);
        if let (
            Point::Affine(x0, _),
            Point::Affine(x1, _),
            Point::Affine(x2, _),
            Point::Affine(x3, _),
        ) = (p0, p1, p2, p3)
        {
            rows.push(eval_rr_monomials(&[x0, x1, x2, x3], curve.p));
            if rows.len() == 22 {
                break;
            }
        }
    }
    nullspace_mod_p(rows, curve.p)
}

#[derive(Clone, Debug)]
pub struct EcLcgRecoveryRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub ell: u32,
    pub rr_nullity: usize,
    pub s3_check_ok: bool,
    pub lsb_exact_match: bool,
    pub point_p0_exact_match: bool,
    pub recovered_rank_idx: Option<usize>,
    pub shortest_norm_ratio: f64,
}

/// Attempt live Hess-Shparlinski / Riemann-Roch multilinear kernel LLL recovery of hidden LSBs & P_0.
pub fn run_eclcg_recovery_instance(
    curve_idx: usize,
    curve: &Curve,
    null_basis: &[Vec<u64>],
    p0_secret: Point,
    ell: u32,
    delta: f64,
) -> EcLcgRecoveryRow {
    let g = curve.gen;
    let p1 = curve.add(p0_secret, g);
    let p2 = curve.add(p1, g);
    let p3 = curve.add(p2, g);
    let (
        Point::Affine(x0, _),
        Point::Affine(x1, _),
        Point::Affine(x2, _),
        Point::Affine(x3, _),
    ) = (p0_secret, p1, p2, p3)
    else {
        panic!("degenerate secret trajectory hit infinity");
    };
    let Point::Affine(xg, _) = g else {
        panic!("generator cannot be infinity");
    };
    let s3_ok = curve.semaev_s3(x0, x1, xg) == 0
        && curve.semaev_s3(x1, x2, xg) == 0
        && curve.semaev_s3(x2, x3, xg) == 0;

    let xs_true = [x0, x1, x2, x3];
    let half = 1u64 << (ell - 1);
    let mask_lsb = (1u64 << ell) - 1;
    let mut xhat = [0u64; 4];
    let mut deltas_true = [0i128; 4];
    for i in 0..4 {
        let trunc = xs_true[i] & !mask_lsb;
        let center = (trunc + half) % curve.p;
        xhat[i] = center;
        let mut diff = i128::from(xs_true[i]) - i128::from(center);
        let p_i128 = i128::from(curve.p);
        if diff > p_i128 / 2 {
            diff -= p_i128;
        } else if diff < -p_i128 / 2 {
            diff += p_i128;
        }
        deltas_true[i] = diff;
    }

    // Substitute x_i = xhat_i + delta_i into each universal multilinear identity.
    let mut mask_to_idx = [0usize; 16];
    for (idx, &m) in RR_MASKS.iter().enumerate() {
        mask_to_idx[m as usize] = idx;
    }

    let mut eqs = Vec::with_capacity(null_basis.len());
    for cvec in null_basis {
        let mut a = vec![0u64; 15];
        for (idx_s, &s_mask) in RR_MASKS.iter().enumerate() {
            let c = cvec[idx_s];
            if c == 0 {
                continue;
            }
            // Enumerate all submasks t_mask of s_mask.
            let mut t_mask = s_mask;
            loop {
                let idx_t = mask_to_idx[t_mask as usize];
                let rem = s_mask ^ t_mask;
                let mut prod = c;
                for (i, &xh) in xhat.iter().enumerate() {
                    if ((rem >> i) & 1) == 1 {
                        prod = mul_mod(prod, xh, curve.p);
                    }
                }
                a[idx_t] = add_mod(a[idx_t], prod, curve.p);
                if t_mask == 0 {
                    break;
                }
                t_mask = (t_mask - 1) & s_mask;
            }
        }
        eqs.push(a);
    }

    let (rref, pivs) = rref_mod_p(eqs, curve.p);
    let mut is_piv = [false; 15];
    for &pc in &pivs {
        is_piv[pc] = true;
    }

    let half_i128 = i128::from(half);
    let mut weights = [1i128; 15];
    for (idx, &m) in RR_MASKS.iter().enumerate() {
        let deg = m.count_ones();
        weights[idx] = half_i128.pow(3 - deg);
    }

    let p_i128 = i128::from(curve.p);
    let mut basis: Vec<Vec<i128>> = Vec::with_capacity(15);
    for &pc in &pivs {
        let mut row = vec![0i128; 15];
        row[pc] = p_i128 * weights[pc];
        basis.push(row);
    }
    for (fc, &piv_flag) in is_piv.iter().enumerate() {
        if piv_flag {
            continue;
        }
        let mut row = vec![0i128; 15];
        row[fc] = weights[fc];
        for (r_idx, &pc) in pivs.iter().enumerate() {
            let mut val = i128::from(sub_mod(0, rref[r_idx][fc], curve.p));
            if val > p_i128 / 2 {
                val -= p_i128;
            }
            row[pc] = val * weights[pc];
        }
        basis.push(row);
    }

    let reduced = lll_reduce(basis, delta, 50_000);
    let v0_norm = vec_norm_l2(&reduced[0]);
    let v1_norm = if reduced.len() > 1 {
        vec_norm_l2(&reduced[1])
    } else {
        v0_norm
    };
    let ratio = if v1_norm > 0.0 { v0_norm / v1_norm } else { 1.0 };

    let idx_x = [
        mask_to_idx[1],
        mask_to_idx[2],
        mask_to_idx[4],
        mask_to_idx[8],
    ];
    let mut lsb_ok = false;
    let mut p0_ok = false;
    let mut rec_rank = None;

    for (rank_i, v) in reduced.iter().take(6).enumerate() {
        if v[0] % weights[0] != 0 {
            continue;
        }
        let sgn = v[0] / weights[0];
        if sgn != 1 && sgn != -1 {
            continue;
        }
        let mut cand_deltas = [0i128; 4];
        let mut div_ok = true;
        for i in 0..4 {
            let col = idx_x[i];
            if v[col] % weights[col] != 0 {
                div_ok = false;
                break;
            }
            cand_deltas[i] = sgn * (v[col] / weights[col]);
            if cand_deltas[i].abs() > half_i128 {
                div_ok = false;
                break;
            }
        }
        if !div_ok {
            continue;
        }
        let mut cand_xs = [0u64; 4];
        for i in 0..4 {
            let mut xv = i128::from(xhat[i]) + cand_deltas[i];
            xv = xv.rem_euclid(p_i128);
            cand_xs[i] = xv as u64;
        }
        // Reconstruct candidate P0 = (cand_xs[0], +/- y0) and check trajectory coordinates!
        let x_rec = cand_xs[0];
        let x2_m = mul_mod(x_rec, x_rec, curve.p);
        let rhs = add_mod(
            add_mod(
                mul_mod(x2_m, x_rec, curve.p),
                mul_mod(curve.a, x_rec, curve.p),
                curve.p,
            ),
            curve.b,
            curve.p,
        );
        let Some(y_root) = sqrt_mod(rhs, curve.p) else {
            continue;
        };
        let y_cands = [
            y_root,
            if y_root == 0 { 0 } else { curve.p - y_root },
        ];
        for &yc in &y_cands {
            let pt0 = Point::Affine(x_rec, yc);
            let pt1 = curve.add(pt0, g);
            let pt2 = curve.add(pt1, g);
            let pt3 = curve.add(pt2, g);
            if let (Point::Affine(rx1, _), Point::Affine(rx2, _), Point::Affine(rx3, _)) =
                (pt1, pt2, pt3)
            {
                if rx1 == cand_xs[1] && rx2 == cand_xs[2] && rx3 == cand_xs[3] {
                    // Verify recovered coordinates match the truncated MSBs
                    let trunc_ok = (0..4).all(|i| (cand_xs[i] & !mask_lsb) == (xs_true[i] & !mask_lsb));
                    if trunc_ok {
                        lsb_ok = cand_deltas == deltas_true;
                        p0_ok = pt0 == p0_secret;
                        rec_rank = Some(rank_i);
                        break;
                    }
                }
            }
        }
        if p0_ok {
            break;
        }
    }

    EcLcgRecoveryRow {
        curve_idx,
        bits: curve.bits,
        p: curve.p,
        order: curve.order,
        ell,
        rr_nullity: null_basis.len(),
        s3_check_ok: s3_ok,
        lsb_exact_match: lsb_ok,
        point_p0_exact_match: p0_ok,
        recovered_rank_idx: rec_rank,
        shortest_norm_ratio: ratio,
    }
}

// ============================================================================
// 6. Panel 1B: ECDLP Full-Coordinate Trajectory & S_3-Difference Lattice Audit
// ============================================================================

/// Build kernel lattice { c in Z^m : sum c_i * vals[i] == 0 mod p } (det = p, dim = m)
/// and return the shortest LLL-reduced nonzero vector and its normalized norm ||v|| / p^(1/m).
pub fn linear_relation_lll(vals: &[u64], p: u64, delta: f64) -> (Vec<i128>, f64) {
    let m = vals.len();
    assert!(m >= 2);
    // Find first nonzero entry as pivot (swap with 0 if needed, then unswap output).
    let piv = vals.iter().position(|&v| v % p != 0).unwrap_or(0);
    if vals[piv].is_multiple_of(p) {
        let mut e = vec![0i128; m];
        e[0] = 1;
        return (e, 1.0 / (p as f64).powf(1.0 / (m as f64)));
    }
    let inv = inv_mod(vals[piv], p).expect("prime modulus");
    let p_i128 = i128::from(p);
    let mut basis = Vec::with_capacity(m);
    // Pivot row: p * e_piv
    let mut prow = vec![0i128; m];
    prow[piv] = p_i128;
    basis.push(prow);
    // Free rows: e_j - (vals[j]/vals[piv] mod p) * e_piv
    for (j, &vj) in vals.iter().enumerate() {
        if j == piv {
            continue;
        }
        let mut row = vec![0i128; m];
        row[j] = 1;
        let mut coeff = i128::from(sub_mod(0, mul_mod(vj, inv, p), p));
        if coeff > p_i128 / 2 {
            coeff -= p_i128;
        }
        row[piv] = coeff;
        basis.push(row);
    }
    let red = lll_reduce(basis, delta, 30_000);
    let v = red[0].clone();
    // Exact verification that sum v_i * vals[i] == 0 mod p
    let mut chk: i128 = 0;
    for i in 0..m {
        chk = (chk + v[i] * i128::from(vals[i])).rem_euclid(p_i128);
    }
    debug_assert_eq!(chk, 0);
    let norm = vec_norm_l2(&v) / (p as f64).powf(1.0 / (m as f64));
    (v, norm)
}

/// Compute raw plug-in mutual information (bits) and Miller-Madow bias-corrected MI (bits)
/// for discrete variables x in 0..nx and y in 0..ny.
pub fn discrete_mi_bits(xs: &[usize], ys: &[usize], nx: usize, ny: usize) -> (f64, f64) {
    let n = xs.len();
    assert_eq!(n, ys.len());
    if n == 0 {
        return (0.0, 0.0);
    }
    let mut joint = vec![0usize; nx * ny];
    let mut px = vec![0usize; nx];
    let mut py = vec![0usize; ny];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        joint[x * ny + y] += 1;
        px[x] += 1;
        py[y] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0f64;
    let mut non_empty_x = 0usize;
    let mut non_empty_y = 0usize;
    for &c in &px {
        if c > 0 {
            non_empty_x += 1;
        }
    }
    for &c in &py {
        if c > 0 {
            non_empty_y += 1;
        }
    }
    for i in 0..nx {
        if px[i] == 0 {
            continue;
        }
        for j in 0..ny {
            let c = joint[i * ny + j];
            if c == 0 {
                continue;
            }
            let pxy = (c as f64) / nf;
            let pxv = (px[i] as f64) / nf;
            let pyv = (py[j] as f64) / nf;
            mi += pxy * (pxy / (pxv * pyv)).log2();
        }
    }
    let df = non_empty_x.saturating_sub(1) * non_empty_y.saturating_sub(1);
    let mm_bias = (df as f64) / (2.0 * nf * std::f64::consts::LN_2);
    let mi_mm = (mi - mm_bias).max(0.0);
    (mi.max(0.0), mi_mm)
}

// ============================================================================
// 7. Panel 2: Dual_EC_DRBG Trapdoor Control, Stream Audit & Pollard Rho
// ============================================================================

#[derive(Clone, Debug)]
pub struct DualEcParams {
    pub curve: Curve,
    pub p_pt: Point,
    pub q_pt: Point,
    pub trapdoor_e: u64,
    pub trapdoor_d: u64,
}

impl DualEcParams {
    pub fn new(curve: Curve, trapdoor_e: u64) -> Self {
        let p_pt = curve.gen;
        let q_pt = curve.scalar_mul(trapdoor_e, p_pt);
        let trapdoor_d = inv_mod(trapdoor_e, curve.order).expect("e invertible mod prime order");
        debug_assert_eq!(curve.scalar_mul(trapdoor_d, q_pt), p_pt);
        Self {
            curve,
            p_pt,
            q_pt,
            trapdoor_e,
            trapdoor_d,
        }
    }

    pub fn step(&self, s: u64, trunc_bits: u32) -> (u64, u64) {
        let out_bits = self.curve.bits - trunc_bits;
        let mask = (1u64 << out_bits) - 1;
        let r_pt = self.curve.scalar_mul(s, self.q_pt);
        let rx = match r_pt {
            Point::Affine(x, _) => x,
            Point::Infinity => 0,
        };
        let output = rx & mask;
        let next_pt = self.curve.scalar_mul(s, self.p_pt);
        let next_x = match next_pt {
            Point::Affine(x, _) => x,
            Point::Infinity => 1,
        };
        let mut s_next = next_x % self.curve.order;
        if s_next == 0 {
            s_next = 1;
        }
        (output, s_next)
    }
}

#[derive(Clone, Debug)]
pub struct DualEcTrapdoorRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub trunc_bits: u32,
    pub max_prefixes: u64,
    pub qr_candidates: u64,
    pub trapdoor_scalar_muls: u64,
    pub total_scalar_muls: u64,
    pub exact_s2_recovered: bool,
    pub exact_next_output_predicted: bool,
    pub within_2_pow_t: bool,
}

/// Live Dual_EC_DRBG trapdoor state recovery using d = e^{-1} mod N.
/// Exploits x([d](-R)) = x([d]R) so each QR prefix needs only 1 trapdoor scalar mul (<= 2^t total).
pub fn run_dual_ec_trapdoor_instance(
    curve_idx: usize,
    params: &DualEcParams,
    s1: u64,
    trunc_bits: u32,
) -> DualEcTrapdoorRow {
    let (r1, s2_true) = params.step(s1, trunc_bits);
    let (r2, s3_true) = params.step(s2_true, trunc_bits);
    let (r3, s4_true) = params.step(s3_true, trunc_bits);
    let (r4_true, _) = params.step(s4_true, trunc_bits);

    let out_bits = params.curve.bits - trunc_bits;
    let max_prefixes = 1u64 << trunc_bits;
    let mut qr_candidates = 0u64;
    let mut trapdoor_muls = 0u64;
    let mut total_muls = 0u64;
    let mut s2_found = None;
    let mut r4_pred = None;

    for h in 0..max_prefixes {
        let x_cand = (h << out_bits) | r1;
        if x_cand >= params.curve.p {
            continue;
        }
        let x2 = mul_mod(x_cand, x_cand, params.curve.p);
        let rhs = add_mod(
            add_mod(
                mul_mod(x2, x_cand, params.curve.p),
                mul_mod(params.curve.a, x_cand, params.curve.p),
                params.curve.p,
            ),
            params.curve.b,
            params.curve.p,
        );
        let Some(y_cand) = sqrt_mod(rhs, params.curve.p) else {
            continue;
        };
        qr_candidates += 1;
        let r_cand = Point::Affine(x_cand, y_cand);
        // Single trapdoor scalar mul: x([d](-R)) == x([d]R) identically!
        let p_cand = params.curve.scalar_mul(params.trapdoor_d, r_cand);
        trapdoor_muls += 1;
        total_muls += 1;
        let mut s2_cand = match p_cand {
            Point::Affine(x, _) => x % params.curve.order,
            Point::Infinity => 1,
        };
        if s2_cand == 0 {
            s2_cand = 1;
        }
        // Check r2
        let (r2_cand, s3_cand) = params.step(s2_cand, trunc_bits);
        total_muls += 2;
        if r2_cand == r2 {
            // Confirm against r3 to eliminate small-field (14b, t=6) prefix collisions
            let (r3_cand, s4_cand) = params.step(s3_cand, trunc_bits);
            total_muls += 2;
            if r3_cand == r3 {
                let (r4_cand, _) = params.step(s4_cand, trunc_bits);
                total_muls += 1;
                s2_found = Some(s2_cand);
                r4_pred = Some(r4_cand);
                break;
            }
        }
    }

    let exact_s2 = s2_found == Some(s2_true);
    let exact_r4 = r4_pred == Some(r4_true);
    DualEcTrapdoorRow {
        curve_idx,
        bits: params.curve.bits,
        p: params.curve.p,
        order: params.curve.order,
        trunc_bits,
        max_prefixes,
        qr_candidates,
        trapdoor_scalar_muls: trapdoor_muls,
        total_scalar_muls: total_muls,
        exact_s2_recovered: exact_s2,
        exact_next_output_predicted: exact_r4,
        within_2_pow_t: trapdoor_muls <= max_prefixes,
    }
}

/// Stream statistics: (bit_ones_fraction, lag1_autocorrelation, low6_collision_count).
pub fn stream_stats(blocks: &[u64], bit_width: u32) -> (f64, f64, f64) {
    let l = blocks.len();
    let total_bits = (l as u64) * u64::from(bit_width);
    let mut ones = 0u64;
    let mask = (1u64 << bit_width) - 1;
    for &b in blocks {
        ones += u64::from((b & mask).count_ones());
    }
    let bit_frac = (ones as f64) / (total_bits as f64);

    // Lag-1 Pearson autocorrelation
    let mut sum_x = 0.0f64;
    let mut sum_y = 0.0f64;
    let m = (l - 1) as f64;
    for i in 0..(l - 1) {
        sum_x += blocks[i] as f64;
        sum_y += blocks[i + 1] as f64;
    }
    let mean_x = sum_x / m;
    let mean_y = sum_y / m;
    let mut cov = 0.0f64;
    let mut var_x = 0.0f64;
    let mut var_y = 0.0f64;
    for i in 0..(l - 1) {
        let dx = (blocks[i] as f64) - mean_x;
        let dy = (blocks[i + 1] as f64) - mean_y;
        cov += dx * dy;
        var_x += dx * dx;
        var_y += dy * dy;
    }
    let autocorr = if var_x > 1e-18 && var_y > 1e-18 {
        cov / (var_x * var_y).sqrt()
    } else {
        0.0
    };

    // Pairwise collision count in 6-bit buckets (mod 64)
    let mut counts = [0u64; 64];
    for &b in blocks {
        counts[(b & 63) as usize] += 1;
    }
    let mut colls = 0u64;
    for &c in &counts {
        if c >= 2 {
            colls += c * (c - 1) / 2;
        }
    }
    (bit_frac, autocorr, colls as f64)
}

#[derive(Clone, Debug)]
pub struct PollardRhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub restarts: u64,
    pub s_rho: f64,
}

/// Teske W=16-adding cycle-free Pollard rho with Brent cycle detection and deterministic restarts.
pub fn pollard_rho_w16(
    curve: &Curve,
    base: Point,
    target: Point,
    rng: &mut SplitMix64,
) -> PollardRhoResult {
    const W: usize = 16;
    let n = curve.order;
    let mut total_ops = 0u64;
    let mut restarts = 0u64;

    for attempt in 0..64u64 {
        if attempt > 0 {
            restarts += 1;
        }
        // Precompute W = 16 random linear combinations R_j = a_j * base + b_j * target
        let mut a_tab = [0u64; W];
        let mut b_tab = [0u64; W];
        let mut r_tab = [Point::Infinity; W];
        for j in 0..W {
            let aj = rng.gen_range_inclusive(1, n - 1);
            let bj = rng.gen_range_inclusive(1, n - 1);
            a_tab[j] = aj;
            b_tab[j] = bj;
            let p1 = curve.scalar_mul(aj, base);
            let p2 = curve.scalar_mul(bj, target);
            r_tab[j] = curve.add(p1, p2);
            // Precomputation amortized into exact group ops? We count walk steps + table setup (2*W).
            total_ops += 2;
        }

        let step_fn = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Affine(x, _) => (x as usize) & (W - 1),
                Point::Infinity => 0,
            };
            let next_pt = curve.add(pt, r_tab[idx]);
            let next_a = add_mod(a, a_tab[idx], n);
            let next_b = add_mod(b, b_tab[idx], n);
            (next_pt, next_a, next_b)
        };

        let a0 = rng.gen_range_inclusive(1, n - 1);
        let b0 = rng.gen_range_inclusive(1, n - 1);
        let start_pt = curve.add(curve.scalar_mul(a0, base), curve.scalar_mul(b0, target));
        total_ops += 2;

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (start_pt, a0, b0);
        let mut hare = step_fn(start_pt, a0, b0);
        total_ops += 1;

        let max_walk = ((30.0 * (n as f64).sqrt()) as u64).max(10_000);
        let mut walk_steps = 0u64;
        while tort.0 != hare.0 && walk_steps < max_walk {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare.0, hare.1, hare.2);
            total_ops += 1;
            walk_steps += 1;
            lam += 1;
        }
        if tort.0 != hare.0 {
            continue;
        }
        let db = sub_mod(hare.2, tort.2, n);
        if db == 0 {
            continue;
        }
        let da = sub_mod(tort.1, hare.1, n);
        if let Some(inv_db) = inv_mod(db, n) {
            let k_rec = mul_mod(da, inv_db, n);
            if curve.scalar_mul(k_rec, base) == target {
                return PollardRhoResult {
                    recovered_k: k_rec,
                    verified: true,
                    group_ops: total_ops,
                    restarts,
                    s_rho: (total_ops as f64) / (n as f64).sqrt(),
                };
            }
        }
    }
    PollardRhoResult {
        recovered_k: 0,
        verified: false,
        group_ops: total_ops,
        restarts,
        s_rho: (total_ops as f64) / (n as f64).sqrt(),
    }
}

/// Exact bounded-cap live trapdoor-free state exhaustion over s1 in 1..N-1.
pub fn run_dual_ec_state_exhaustion(
    params: &DualEcParams,
    r1: u64,
    r2: u64,
    trunc_bits: u32,
) -> (Option<u64>, u64) {
    let out_bits = params.curve.bits - trunc_bits;
    let mask = (1u64 << out_bits) - 1;
    let mut cur_q = params.q_pt;
    let mut group_ops = 0u64;
    for s in 1..params.curve.order {
        if let Point::Affine(x, _) = cur_q {
            if (x & mask) == r1 {
                let (_, s2_cand) = params.step(s, trunc_bits);
                let (r2_cand, _) = params.step(s2_cand, trunc_bits);
                group_ops += 2 * u64::from(params.curve.bits);
                if r2_cand == r2 {
                    return (Some(s2_cand), group_ops);
                }
            }
        }
        cur_q = params.curve.add(cur_q, params.q_pt);
        group_ops += 1;
    }
    (None, group_ops)
}

// ============================================================================
// 8. Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_curve_group_law_and_semaev_s3() {
        let mut rng = SplitMix64::new(12345);
        let c = generate_prime_order_curve(16, &mut rng);
        assert!(is_prime_u64(c.p));
        assert!(is_prime_u64(c.order));
        assert!(c.is_on_curve(c.gen));
        assert_eq!(c.scalar_mul(c.order, c.gen), Point::Infinity);
        let p0 = c.scalar_mul(42, c.gen);
        let p1 = c.add(p0, c.gen);
        if let (Point::Affine(x0, _), Point::Affine(x1, _), Point::Affine(xg, _)) =
            (p0, p1, c.gen)
        {
            assert_eq!(c.semaev_s3(x0, x1, xg), 0);
        } else {
            panic!("unexpected infinity");
        }
    }

    #[test]
    fn test_eclcg_rr_nullity_and_lll_recovery() {
        let mut rng = SplitMix64::new(98765);
        let c = generate_prime_order_curve(22, &mut rng);
        let null_basis = compute_eclcg_rr_nullspace(&c, &mut rng);
        assert_eq!(null_basis.len(), 7);
        let p0 = c.scalar_mul(1337, c.gen);
        for ell in [2u32, 4u32] {
            let row = run_eclcg_recovery_instance(0, &c, &null_basis, p0, ell, 0.99);
            assert!(row.s3_check_ok);
            assert!(row.lsb_exact_match, "failed LSB recovery at ell={}", ell);
            assert!(row.point_p0_exact_match, "failed P0 recovery at ell={}", ell);
        }
    }

    #[test]
    fn test_dual_ec_trapdoor_and_pollard_rho() {
        let mut rng = SplitMix64::new(55555);
        let c = generate_prime_order_curve(15, &mut rng);
        let e = rng.gen_range_inclusive(2, c.order - 2);
        let params = DualEcParams::new(c, e);
        let s1 = rng.gen_range_inclusive(2, c.order - 2);
        for t in [0u32, 2, 4, 6] {
            let res = run_dual_ec_trapdoor_instance(0, &params, s1, t);
            assert!(res.exact_s2_recovered);
            assert!(res.exact_next_output_predicted);
            assert!(res.within_2_pow_t);
        }
        let rho = pollard_rho_w16(&c, params.p_pt, params.q_pt, &mut rng);
        assert!(rho.verified);
        assert_eq!(rho.recovered_k, e);
    }

    #[test]
    fn test_discrete_mi_independence_and_dependence() {
        // Perfect dependence: x == y over 4 values => 2.0 bits
        let xs: Vec<usize> = (0..400).map(|i| i % 4).collect();
        let (mi_dep, _) = discrete_mi_bits(&xs, &xs, 4, 4);
        assert!((mi_dep - 2.0).abs() < 1e-9);
        // Exact product distribution => 0.0 bits
        let mut x2 = Vec::new();
        let mut y2 = Vec::new();
        for i in 0..4 {
            for j in 0..4 {
                for _ in 0..25 {
                    x2.push(i);
                    y2.push(j);
                }
            }
        }
        let (mi_ind, mi_mm) = discrete_mi_bits(&x2, &y2, 4, 4);
        assert!(mi_ind < 1e-12);
        assert_eq!(mi_mm, 0.0);
    }

    #[test]
    fn test_linear_relation_lll_and_exhaustion_and_stream_stats() {
        let mut rng = SplitMix64::new(77777);
        let c = generate_prime_order_curve(14, &mut rng);
        let vals: Vec<u64> = (0..8)
            .map(|i| match c.scalar_mul(i + 5, c.gen) {
                Point::Affine(x, _) => x,
                Point::Infinity => 0,
            })
            .collect();
        let (v, nrm) = linear_relation_lll(&vals, c.p, 0.99);
        let mut sum: i128 = 0;
        for (&ci, &xi) in v.iter().zip(vals.iter()) {
            sum = (sum + ci * i128::from(xi)).rem_euclid(i128::from(c.p));
        }
        assert_eq!(sum, 0);
        assert!(nrm > 0.0 && nrm < 10.0);

        let e = rng.gen_range_inclusive(3, c.order - 3);
        let params = DualEcParams::new(c, e);
        let s1 = rng.gen_range_inclusive(2, c.order - 2);
        let (r1, s2_true) = params.step(s1, 2);
        let (r2, _) = params.step(s2_true, 2);
        let (found_s2, ops) = run_dual_ec_state_exhaustion(&params, r1, r2, 2);
        assert_eq!(found_s2, Some(s2_true));
        assert!(ops > 0);

        let mut s_cur = s1;
        let mut blocks = Vec::with_capacity(64);
        for _ in 0..64 {
            let (out, sn) = params.step(s_cur, 2);
            blocks.push(out);
            s_cur = sn;
        }
        let (bias, ac, colls) = stream_stats(&blocks, c.bits - 2);
        assert!(bias > 0.2 && bias < 0.8);
        assert!(ac.abs() <= 1.0);
        assert!(colls >= 0.0);
    }
}
