use std::collections::HashMap;

/// Deterministic SplitMix64 PRNG (`splitmix64-v1`).
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

#[derive(Default, Clone, Copy, Debug)]
pub struct FieldOps {
    pub fmul: u64,
    pub finv: u64,
}

impl FieldOps {
    #[inline]
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { p - (b - a) }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t): (i128, i128) = (0, 1);
    let (mut r, mut new_r): (i128, i128) = (m as i128, a as i128);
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
        t += m as i128;
    }
    Some(t as u64)
}

/// Deterministic Miller-Rabin primality test exact for all `u64`.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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

pub fn sample_prime_bits(rng: &mut SplitMix64, bits: u32) -> u64 {
    assert!((4..=60).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let mask = (1u64 << bits) - 1;
    loop {
        let cand = ((rng.next_u64() & mask) | lo | 1) | (1u64 << (bits - 1));
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Tonelli-Shanks square root mod odd prime `p`.
pub fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if pow_mod(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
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
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mul_mod(t, t, p);
        while t2 != 1 {
            t2 = mul_mod(t2, t2, p);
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

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub g: Point,
    pub bits: u32,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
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
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    Point::Aff(x, 0)
                } else {
                    Point::Aff(x, self.p - y)
                }
            }
        }
    }

    pub fn add_counted(&self, p1: Point, p2: Point, ops: &mut FieldOps) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling
                    let x1_sq = mul_mod(x1, x1, self.p);
                    let num = add_mod(
                        add_mod(x1_sq, add_mod(x1_sq, x1_sq, self.p), self.p),
                        self.a,
                        self.p,
                    );
                    let den = add_mod(y1, y1, self.p);
                    ops.finv += 1;
                    let inv = inv_mod(den, self.p).expect("nonzero 2y in doubling");
                    let lam = mul_mod(num, inv, self.p);
                    let lam2 = mul_mod(lam, lam, self.p);
                    let x3 = sub_mod(sub_mod(lam2, x1, self.p), x1, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    ops.fmul += 4;
                    Point::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    ops.finv += 1;
                    let inv = inv_mod(den, self.p).expect("nonzero x2-x1");
                    let lam = mul_mod(num, inv, self.p);
                    let lam2 = mul_mod(lam, lam, self.p);
                    let x3 = sub_mod(sub_mod(lam2, x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    ops.fmul += 3;
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = FieldOps::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn mul_counted(&self, mut k: u64, mut base: Point, ops: &mut FieldOps) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_counted(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_counted(base, base, ops);
            }
        }
        acc
    }

    pub fn mul(&self, k: u64, base: Point) -> Point {
        let mut dummy = FieldOps::default();
        self.mul_counted(k, base, &mut dummy)
    }

    pub fn mul_signed_counted(&self, k: i128, base: Point, ops: &mut FieldOps) -> Point {
        if k == 0 {
            return Point::Inf;
        }
        let mag = (k.unsigned_abs() % (self.order as u128)) as u64;
        let pt = self.mul_counted(mag, base, ops);
        if k < 0 { self.neg(pt) } else { pt }
    }

    pub fn sample_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let x2 = mul_mod(x, x, self.p);
            let rhs = add_mod(
                add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = sqrt_mod_p(rhs, self.p) {
                let y_final = if (rng.next_u64() & 1) == 1 && y != 0 {
                    self.p - y
                } else {
                    y
                };
                return Point::Aff(x, y_final);
            }
        }
    }
}

/// Exact BSGS order finding inside the Hasse interval `[p+1-2*sqrt(p), p+1+2*sqrt(p)]`.
/// Returns `Some(order)` when a unique prime order in the Hasse interval is confirmed.
fn find_prime_order_hasse(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    let raw = Curve {
        p,
        a,
        b,
        order: 0,
        g: Point::Inf,
        bits: 0,
    };
    let h = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
    let lo = (p + 1).saturating_sub(h);
    let hi = p + 1 + h;
    let span = hi - lo + 1;
    let step = ((span as f64).sqrt().ceil() as u64).max(2);

    // Sample a point P != Inf
    let mut pt = Point::Inf;
    for _ in 0..32 {
        let cand = raw.sample_point(rng);
        if cand != Point::Inf {
            pt = cand;
            break;
        }
    }
    if pt == Point::Inf {
        return None;
    }

    // Baby steps: j * P for j in 0..step
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(step as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..step {
        baby.entry(cur).or_insert(j);
        cur = raw.add(cur, pt);
    }
    let giant_stride = raw.mul(step, pt);
    let neg_stride = raw.neg(giant_stride);

    let mut q = raw.mul(lo, pt);
    let mut candidates: Vec<u64> = Vec::new();
    let max_i = span / step + 2;
    for i in 0..=max_i {
        // Check q == -j*P => (lo + i*step + j)*P == Inf, or q == +j*P => (lo + i*step - j)*P == Inf
        let neg_q = raw.neg(q);
        if let Some(&j) = baby.get(&neg_q) {
            let n = lo + i * step + j;
            if n >= lo && n <= hi && !candidates.contains(&n) {
                candidates.push(n);
            }
        }
        if let Some(&j) = baby.get(&q) {
            let base_n = lo + i * step;
            if base_n >= j {
                let n = base_n - j;
                if n >= lo && n <= hi && !candidates.contains(&n) {
                    candidates.push(n);
                }
            }
        }
        q = raw.add(q, giant_stride);
        let _ = neg_stride;
    }

    // Filter to strictly prime candidates that annihilate 4 independent random points
    let mut valid_primes: Vec<u64> = Vec::new();
    for &n in &candidates {
        if n <= 3 || !is_prime_u64(n) {
            continue;
        }
        if raw.mul(n, pt) != Point::Inf {
            continue;
        }
        let mut all_ok = true;
        for _ in 0..4 {
            let rpt = raw.sample_point(rng);
            if raw.mul(n, rpt) != Point::Inf {
                all_ok = false;
                break;
            }
        }
        if all_ok {
            valid_primes.push(n);
        }
    }
    if valid_primes.len() == 1 {
        let ord = valid_primes[0];
        if ord != p {
            // Avoid anomalous #E(F_p) == p curves
            return Some((ord, pt));
        }
    }
    None
}

pub fn sample_prime_order_curve(rng: &mut SplitMix64, bits: u32) -> Curve {
    loop {
        let p = sample_prime_bits(rng, bits);
        if p <= 11 {
            continue;
        }
        for _ in 0..24 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            // Non-singular: 4a^3 + 27b^2 != 0 mod p (j != 0, 1728 since a, b != 0)
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            if let Some((order, g)) = find_prime_order_hasse(p, a, b, rng) {
                return Curve {
                    p,
                    a,
                    b,
                    order,
                    g,
                    bits,
                };
            }
        }
    }
}

/// Exact matrix determinant modulo prime `p` via Gaussian elimination.
pub fn det_mod_p(mat_in: &[Vec<u64>], p: u64) -> u64 {
    let n = mat_in.len();
    if n == 0 {
        return 1 % p;
    }
    let mut mat: Vec<Vec<u64>> = mat_in
        .iter()
        .map(|row| row.iter().map(|&v| v % p).collect())
        .collect();
    let mut det = 1u64;
    for col in 0..n {
        let mut piv = None;
        for (r, row) in mat.iter().enumerate().skip(col) {
            if row[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(pr) = piv else {
            return 0;
        };
        if pr != col {
            mat.swap(pr, col);
            det = if det == 0 { 0 } else { p - det };
        }
        let pv = mat[col][col];
        det = mul_mod(det, pv, p);
        let inv = inv_mod(pv, p).expect("prime p");
        for r in (col + 1)..n {
            let factor = mul_mod(mat[r][col], inv, p);
            if factor != 0 {
                let piv_row_vals = mat[col].clone();
                for (dst, &src) in mat[r][col..n].iter_mut().zip(&piv_row_vals[col..n]) {
                    let sub = mul_mod(factor, src, p);
                    *dst = sub_mod(*dst, sub, p);
                }
            }
        }
    }
    det
}

/// Exact rank modulo prime `p`.
pub fn rank_mod_p(mat_in: &[Vec<u64>], p: u64) -> usize {
    if mat_in.is_empty() {
        return 0;
    }
    let rows = mat_in.len();
    let cols = mat_in[0].len();
    let mut mat: Vec<Vec<u64>> = mat_in
        .iter()
        .map(|row| row.iter().map(|&v| v % p).collect())
        .collect();
    let mut rank = 0usize;
    for col in 0..cols {
        if rank == rows {
            break;
        }
        let mut piv = None;
        for (r, row) in mat.iter().enumerate().skip(rank) {
            if row[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(pr) = piv else {
            continue;
        };
        mat.swap(rank, pr);
        let inv = inv_mod(mat[rank][col], p).expect("prime p");
        for r in (rank + 1)..rows {
            let factor = mul_mod(mat[r][col], inv, p);
            if factor != 0 {
                let piv_row_vals = mat[rank].clone();
                for (dst, &src) in mat[r][col..cols].iter_mut().zip(&piv_row_vals[col..cols]) {
                    let sub = mul_mod(factor, src, p);
                    *dst = sub_mod(*dst, sub, p);
                }
            }
        }
        rank += 1;
    }
    rank
}

/// Exact linear system solve `A x == b mod p` for full-column-rank `m x n` matrix `A` (`m >= n`).
pub fn solve_linear_mod_p(a_in: &[Vec<u64>], b_in: &[u64], p: u64) -> Option<Vec<u64>> {
    let m = a_in.len();
    if m == 0 || b_in.len() != m {
        return None;
    }
    let n = a_in[0].len();
    let mut aug: Vec<Vec<u64>> = a_in
        .iter()
        .zip(b_in.iter())
        .map(|(row, &bv)| {
            let mut r: Vec<u64> = row.iter().map(|&v| v % p).collect();
            r.push(bv % p);
            r
        })
        .collect();
    let mut row = 0usize;
    let mut piv_cols = Vec::with_capacity(n);
    for col in 0..n {
        if row == m {
            break;
        }
        let mut piv = None;
        for (r, rr) in aug.iter().enumerate().skip(row) {
            if rr[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let pr = piv?;
        aug.swap(row, pr);
        let inv = inv_mod(aug[row][col], p)?;
        for v in &mut aug[row] {
            *v = mul_mod(*v, inv, p);
        }
        for r in 0..m {
            if r == row {
                continue;
            }
            let f = aug[r][col];
            if f != 0 {
                let piv_row_vals = aug[row].clone();
                for (dst, &src) in aug[r][col..=n].iter_mut().zip(&piv_row_vals[col..=n]) {
                    let sub = mul_mod(f, src, p);
                    *dst = sub_mod(*dst, sub, p);
                }
            }
        }
        piv_cols.push(col);
        row += 1;
    }
    if piv_cols.len() != n {
        return None;
    }
    for aug_row in aug.iter().take(m).skip(n) {
        if aug_row[n] != 0 {
            return None;
        }
    }
    let mut x = vec![0u64; n];
    for (i, &c) in piv_cols.iter().enumerate() {
        x[c] = aug[i][n];
    }
    Some(x)
}

/// Exact right-kernel basis `K` (`m x (m - rank)`) of `V` (`r x m`) modulo prime `p`.
/// Returns `(K, free_cols)` where restricting `K` to `free_cols` is the identity matrix.
pub fn right_kernel_mod_p(v_in: &[Vec<u64>], p: u64) -> (Vec<Vec<u64>>, Vec<usize>) {
    let r = v_in.len();
    let m = v_in[0].len();
    let mut mat: Vec<Vec<u64>> = v_in
        .iter()
        .map(|row| row.iter().map(|&v| v % p).collect())
        .collect();
    let mut pivots = Vec::new();
    let mut cur = 0usize;
    for col in 0..m {
        if cur == r {
            break;
        }
        let mut piv = None;
        for (rr, row) in mat.iter().enumerate().skip(cur) {
            if row[col] != 0 {
                piv = Some(rr);
                break;
            }
        }
        let Some(pr) = piv else {
            continue;
        };
        mat.swap(cur, pr);
        let inv = inv_mod(mat[cur][col], p).expect("prime p");
        for val in &mut mat[cur] {
            *val = mul_mod(*val, inv, p);
        }
        for rr in 0..r {
            if rr == cur {
                continue;
            }
            let f = mat[rr][col];
            if f != 0 {
                let piv_row_vals = mat[cur].clone();
                for (dst, &src) in mat[rr][col..m].iter_mut().zip(&piv_row_vals[col..m]) {
                    let sub = mul_mod(f, src, p);
                    *dst = sub_mod(*dst, sub, p);
                }
            }
        }
        pivots.push(col);
        cur += 1;
    }
    let mut is_piv = vec![false; m];
    for &pc in &pivots {
        is_piv[pc] = true;
    }
    let free_cols: Vec<usize> = (0..m).filter(|&c| !is_piv[c]).collect();
    let k_dim = free_cols.len();
    let mut kern = vec![vec![0u64; k_dim]; m];
    for (j, &fc) in free_cols.iter().enumerate() {
        kern[fc][j] = 1;
        for (i, &pc) in pivots.iter().enumerate() {
            let v = mat[i][fc];
            kern[pc][j] = if v == 0 { 0 } else { p - v };
        }
    }
    (kern, free_cols)
}
