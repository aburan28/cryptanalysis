use std::collections::HashMap;

/// Deterministic splitmix64 PRNG (matching SEEDS.json prng="splitmix64-v1").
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
    pub fn gen_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        if hi_excl <= lo {
            return lo;
        }
        lo + (self.next_u64() % (hi_excl - lo))
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= p as u128 { (s - p as u128) as u64 } else { s as u64 }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { ((a as u128) + (p as u128) - (b as u128)) as u64 }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, m);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod(base, base, m);
        }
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
    if a == 0 || m <= 1 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, (a % m) as i128);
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

/// Deterministic Miller-Rabin primality test exact for all u64.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    let witnesses = [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022];
    'outer: for &a in &witnesses {
        if a % n == 0 {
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
    let r = pow_mod(a, (p - 1) / 2, p);
    if r == 1 { 1 } else { -1 }
}

pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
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
    while q.is_multiple_of(2) {
        q /= 2;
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
        let mut tmp = mul_mod(t, t, p);
        while tmp != 1 {
            tmp = mul_mod(tmp, tmp, p);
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
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldOps {
    pub fmul: u64,
    pub finv: u64,
}

impl FieldOps {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
}

impl Curve {
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        let ax = mul_mod(self.a, x, self.p);
        add_mod(add_mod(x3, ax, self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => mul_mod(y, y, self.p) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = FieldOps::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn add_counted(&self, p1: Point, p2: Point, ops: &mut FieldOps) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, self.p), self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let inv = inv_mod(den, self.p).unwrap();
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    ops.fmul += 4;
                    ops.finv += 1;
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let inv = inv_mod(den, self.p).unwrap();
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    ops.fmul += 3;
                    ops.finv += 1;
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul_scalar(&self, pt: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base);
            }
        }
        acc
    }

    pub fn eval_s3_raw_mod_p(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let diff = sub_mod(x1, x2, p);
        let diff2 = mul_mod(diff, diff, p);
        let x3_2 = mul_mod(x3, x3, p);
        let t1 = mul_mod(diff2, x3_2, p);
        let e1 = add_mod(x1, x2, p);
        let e2 = mul_mod(x1, x2, p);
        let inner = add_mod(mul_mod(e1, add_mod(e2, self.a, p), p), mul_mod(2, self.b, p), p);
        let t2 = mul_mod(mul_mod(2, inner, p), x3, p);
        let d3 = sub_mod(e2, self.a, p);
        let t3 = mul_mod(d3, d3, p);
        let t4 = mul_mod(mul_mod(4, self.b, p), e1, p);
        sub_mod(add_mod(sub_mod(t1, t2, p), t3, p), t4, p)
    }

    pub fn eval_s3_sym_mod_p(&self, e1: u64, e2: u64, xq: u64) -> u64 {
        let p = self.p;
        let xq2 = mul_mod(xq, xq, p);
        let c02 = 1u64;
        let c11 = sub_mod(0, mul_mod(2, xq, p), p);
        let c20 = xq2;
        let c01 = sub_mod(0, add_mod(mul_mod(4, xq2, p), mul_mod(2, self.a, p), p), p);
        let c10 = sub_mod(0, add_mod(mul_mod(2, mul_mod(self.a, xq, p), p), mul_mod(4, self.b, p), p), p);
        let c00 = sub_mod(mul_mod(self.a, self.a, p), mul_mod(4, mul_mod(self.b, xq, p), p), p);

        let mut acc = c00;
        acc = add_mod(acc, mul_mod(c10, e1, p), p);
        acc = add_mod(acc, mul_mod(c01, e2, p), p);
        acc = add_mod(acc, mul_mod(c20, mul_mod(e1, e1, p), p), p);
        acc = add_mod(acc, mul_mod(c11, mul_mod(e1, e2, p), p), p);
        acc = add_mod(acc, mul_mod(c02, mul_mod(e2, e2, p), p), p);
        acc
    }

    pub fn lift_x(&self, x: u64) -> Option<Point> {
        let y = mod_sqrt(self.rhs(x), self.p)?;
        let y_can = y.min(self.p - y);
        Some(Point::Affine(x, y_can))
    }
}

pub fn sample_prime_with_bits(rng: &mut SplitMix64, bits: u32) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let cand = rng.gen_range(lo, hi) | 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Exact point count via Legendre symbols for small primes (12..18b).
pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
    let mut sum: i64 = 0;
    for x in 0..p {
        let x2 = mul_mod(x, x, p);
        let x3 = mul_mod(x2, x, p);
        let rhs = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
        sum += legendre_symbol(rhs, p) as i64;
    }
    ((p as i64) + 1 + sum) as u64
}

/// Fast Hasse-interval BSGS prime-order detector for 28..40b curves.
/// If a prime N in the Hasse interval annihilates G != Inf (and a second random point H != Inf),
/// then because N > 4*sqrt(p) for p >= 2^10, N is PROVABLY the exact group order #E(F_p).
fn detect_prime_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    let tmp = Curve { p, a, b, n: 0, g: Point::Inf };
    // Find a random non-identity point G
    let mut g = Point::Inf;
    for _ in 0..200 {
        let x = rng.gen_range(1, p);
        if let Some(pt) = tmp.lift_x(x) {
            g = pt;
            break;
        }
    }
    if g == Point::Inf {
        return None;
    }
    let two_sqrt = ((2.0 * (p as f64).sqrt()).ceil() as u64) + 2;
    let m_step = ((two_sqrt as f64).sqrt().ceil() as u64).max(4);
    let mut baby: HashMap<u64, u64> = HashMap::with_capacity((m_step as usize) + 2);
    let mut cur = Point::Inf;
    for j in 0..=m_step {
        if let Point::Affine(x, _) = cur {
            baby.entry(x).or_insert(j);
        } else {
            baby.entry(u64::MAX).or_insert(j);
        }
        cur = tmp.add(cur, g);
    }
    let step_pt = tmp.mul_scalar(g, 2 * m_step);
    let base = tmp.mul_scalar(g, p + 1);
    let n_giant = (two_sqrt / (2 * m_step)) + 2;

    let mut pos = base;
    let mut neg_pos = base;
    let neg_step = tmp.neg(step_pt);

    let mut cand_orders = Vec::new();
    for i in 0..=n_giant {
        for &(pt, sign_i) in &[(pos, i as i64), (neg_pos, -(i as i64))] {
            let key = match pt {
                Point::Inf => u64::MAX,
                Point::Affine(x, _) => x,
            };
            if let Some(&j) = baby.get(&key) {
                for &sj in &[j as i64, -(j as i64)] {
                    let delta = sign_i * (2 * (m_step as i64)) + sj;
                    let ord_i128 = (p as i128) + 1 + (delta as i128);
                    if ord_i128 > 0 {
                        let ord = ord_i128 as u64;
                        if tmp.mul_scalar(g, ord) == Point::Inf {
                            cand_orders.push(ord);
                        }
                    }
                }
            }
        }
        pos = tmp.add(pos, step_pt);
        neg_pos = tmp.add(neg_pos, neg_step);
    }

    cand_orders.sort_unstable();
    cand_orders.dedup();
    for ord in cand_orders {
        let diff = ord.abs_diff(p + 1);
        if diff <= two_sqrt && is_prime_u64(ord) {
            // Confirm with a second independent point
            for _ in 0..50 {
                let x = rng.gen_range(1, p);
                if let Some(h) = tmp.lift_x(x) {
                    if tmp.mul_scalar(h, ord) == Point::Inf {
                        return Some((ord, g));
                    } else {
                        return None;
                    }
                }
            }
        }
    }
    None
}

/// Generate a strictly prime-order non-singular short-Weierstrass curve (j != 0, 1728).
pub fn sample_prime_order_curve(rng: &mut SplitMix64, bits: u32, min_tiny_fb: Option<(u64, usize)>) -> Curve {
    loop {
        let p = sample_prime_with_bits(rng, bits);
        for _attempt in 0..64 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let disc = add_mod(
                mul_mod(4, mul_mod(a, mul_mod(a, a, p), p), p),
                mul_mod(27, mul_mod(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            if let Some((x_lim, min_pts)) = min_tiny_fb {
                let tmp = Curve { p, a, b, n: 0, g: Point::Inf };
                let mut cnt = 0usize;
                for x in 1..x_lim {
                    if tmp.lift_x(x).is_some() {
                        cnt += 1;
                    }
                }
                if cnt < min_pts {
                    continue;
                }
            }
            if bits <= 18 {
                let n = count_points_exact(p, a, b);
                if n != p && is_prime_u64(n) {
                    let tmp = Curve { p, a, b, n, g: Point::Inf };
                    for x in 1..p {
                        if let Some(g) = tmp.lift_x(x) {
                            if tmp.mul_scalar(g, n) == Point::Inf {
                                return Curve { p, a, b, n, g };
                            }
                        }
                    }
                }
            } else if let Some((n, g)) = detect_prime_order_bsgs(p, a, b, rng) {
                if n != p {
                    return Curve { p, a, b, n, g };
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub ops30: u64,
    pub peak_bytes: usize,
    pub restarts: u32,
}

/// W=16 adding-walk Pollard rho with <-1> negation map (y -> min(y, p-y)) and Brent cycle detection.
pub fn pollard_rho_w16_neg(curve: &Curve, q: Point, seed: u64) -> RhoResult {
    const W: usize = 16;
    let n = curve.n;
    let mut rng = SplitMix64::new(seed);
    let mut total_steps = 0u64;
    let mut ops = FieldOps::default();
    let mut restarts = 0u32;

    // Peak RAM: W=16 table of (Point, u64, u64) = 16 * 32 = 512 bytes + walk state = ~640 bytes (< 2 KiB)
    let peak_bytes = W * 32 + 128;

    loop {
        let mut step_pts = [Point::Inf; W];
        let mut step_a = [0u64; W];
        let mut step_b = [0u64; W];
        for i in 0..W {
            let a_i = rng.gen_range(1, n);
            let b_i = rng.gen_range(1, n);
            step_a[i] = a_i;
            step_b[i] = b_i;
            step_pts[i] = curve.add(curve.mul_scalar(curve.g, a_i), curve.mul_scalar(q, b_i));
        }

        let canonicalize = |pt: Point, a: u64, b: u64| -> (Point, u64, u64, bool) {
            match pt {
                Point::Inf => (Point::Inf, a, b, false),
                Point::Affine(x, y) => {
                    if y > curve.p - y {
                        (
                            Point::Affine(x, curve.p - y),
                            if a == 0 { 0 } else { n - a },
                            if b == 0 { 0 } else { n - b },
                            true,
                        )
                    } else {
                        (pt, a, b, false)
                    }
                }
            }
        };

        let a0 = rng.gen_range(1, n);
        let b0 = rng.gen_range(1, n);
        let p0 = curve.add(curve.mul_scalar(curve.g, a0), curve.mul_scalar(q, b0));
        let (mut cur, mut ca, mut cb, _) = canonicalize(p0, a0, b0);

        let step_fn = |pt: Point, a: u64, b: u64, ops: &mut FieldOps| -> (Point, u64, u64) {
            let base_idx = match pt {
                Point::Inf => 0usize,
                Point::Affine(x, _) => (x as usize) & (W - 1),
            };
            for off in 0..W {
                let idx = (base_idx + off) & (W - 1);
                let raw = curve.add_counted(pt, step_pts[idx], ops);
                let na = add_mod(a, step_a[idx], n);
                let nb = add_mod(b, step_b[idx], n);
                let (c_pt, c_a, c_b, negated) = canonicalize(raw, na, nb);
                let next_idx = match c_pt {
                    Point::Inf => 0usize,
                    Point::Affine(x, _) => (x as usize) & (W - 1),
                };
                // Stateless Wiener-Zuccherato 2-cycle escape: if negated and next_idx == idx,
                // then c_pt + S_idx = -pt -> canonicalizes back to pt. Advance off deterministically!
                if !(negated && next_idx == idx) {
                    return (c_pt, c_a, c_b);
                }
            }
            let raw = curve.add_counted(pt, pt, ops);
            let (c_pt, c_a, c_b, _) = canonicalize(raw, add_mod(a, a, n), add_mod(b, b, n));
            (c_pt, c_a, c_b)
        };

        // Brent cycle detection with 2-cycle escape check
        let mut power = 1u64;
        let mut lam = 1u64;
        let (mut tort, mut ta, mut tb) = (cur, ca, cb);
        let next = step_fn(cur, ca, cb, &mut ops);
        cur = next.0;
        ca = next.1;
        cb = next.2;
        total_steps += 1;

        let max_steps_this_restart = 20 * ((n as f64).sqrt() as u64 + 64);
        let mut local_steps = 1u64;
        let mut found = None;

        while local_steps < max_steps_this_restart {
            if cur == tort {
                // Collision: ca*G + cb*Q == ±(ta*G + tb*Q). Because canonicalized, signs match!
                let db = sub_mod(cb, tb, n);
                if db != 0 {
                    let da = sub_mod(ta, ca, n);
                    let k = mul_mod(da, inv_mod(db, n).unwrap(), n);
                    if curve.mul_scalar(curve.g, k) == q {
                        found = Some(k);
                        break;
                    }
                    let k_neg = sub_mod(0, k, n);
                    if curve.mul_scalar(curve.g, k_neg) == q {
                        found = Some(k_neg);
                        break;
                    }
                }
                // Fruitless 2-cycle or degenerate collision -> restart
                break;
            }
            if power == lam {
                tort = cur;
                ta = ca;
                tb = cb;
                power <<= 1;
                lam = 0;
            }
            let next = step_fn(cur, ca, cb, &mut ops);
            cur = next.0;
            ca = next.1;
            cb = next.2;
            lam += 1;
            local_steps += 1;
            total_steps += 1;
        }

        if let Some(k_rec) = found {
            return RhoResult {
                k_rec,
                verified: curve.mul_scalar(curve.g, k_rec) == q,
                steps: total_steps,
                ops30: ops.ops30(),
                peak_bytes,
                restarts,
            };
        }
        restarts += 1;
    }
}

/// Exact GF(N) Gaussian elimination for linear relation matrix:
/// Each row represents sum_j row[j] * dlog(B_j) == rhs (mod N), with last two columns being (a_t, b_t)
/// so we solve for a nullspace vector where b_coeff != 0 (or direct elimination of factor-base logs).
pub fn solve_dlog_from_relations(
    fb_size: usize,
    relations: &[(Vec<u64>, u64, u64)], // (fb_coeffs[fb_size], a_t, b_t) meaning sum c_j B_j = a_t G + b_t Q
    n: u64,
) -> Option<u64> {
    // Augment matrix: [fb_coeffs | a_t | b_t] of width fb_size + 2
    let cols = fb_size + 2;
    let mut mat: Vec<Vec<u64>> = relations
        .iter()
        .map(|(c, a, b)| {
            let mut row = Vec::with_capacity(cols);
            row.extend_from_slice(c);
            row.push(*a % n);
            row.push(*b % n);
            row
        })
        .collect();

    let rows = mat.len();
    let mut piv_row = 0usize;
    for col in 0..fb_size {
        if piv_row >= rows {
            break;
        }
        let mut found = None;
        for (r, row) in mat.iter().enumerate().skip(piv_row) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(pr) = found else { continue };
        mat.swap(piv_row, pr);
        let inv = inv_mod(mat[piv_row][col], n)?;
        for cell in mat[piv_row].iter_mut().take(cols).skip(col) {
            *cell = mul_mod(*cell, inv, n);
        }
        let piv_vals = mat[piv_row].clone();
        for (r, row) in mat.iter_mut().enumerate() {
            if r != piv_row && row[col] != 0 {
                let f = row[col];
                for (cell, &pv) in row.iter_mut().zip(piv_vals.iter()).take(cols).skip(col) {
                    let sub = mul_mod(f, pv, n);
                    *cell = sub_mod(*cell, sub, n);
                }
            }
        }
        piv_row += 1;
    }

    // Any row >= piv_row has all fb_coeffs == 0, meaning 0 == a_rem * G + b_rem * Q (mod N)!
    for row in mat.iter().skip(piv_row) {
        let a_rem = row[fb_size];
        let b_rem = row[fb_size + 1];
        if b_rem != 0 {
            let inv_b = inv_mod(b_rem, n)?;
            let k = mul_mod(sub_mod(0, a_rem, n), inv_b, n);
            return Some(k);
        }
    }
    None
}
