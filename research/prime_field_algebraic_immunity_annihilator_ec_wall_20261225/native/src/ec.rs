//! Exact prime-field elliptic curve arithmetic, prime-order curve generation (Shanks-Mestre BSGS),
//! and live W=16 negation Pollard rho solver.

use std::collections::HashMap;
use crate::prng::SplitMix64;

pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = a as u128 + b as u128;
    if s >= m as u128 {
        (s - m as u128) as u64
    } else {
        s as u64
    }
}

pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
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

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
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

/// Deterministic Miller-Rabin primality test (exact for all 64-bit unsigned integers).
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
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a.is_multiple_of(n) {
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

/// Tonelli-Shanks modular square root mod odd prime `p`.
pub fn sqrt_mod_prime(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if pow_mod(a, (p - 1) >> 1, p) != 1 {
        return None;
    }
    if (p & 3) == 3 {
        return Some(pow_mod(a, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) >> 1, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, (q + 1) >> 1, p);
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
    pub n: u64, // certified prime order #E(F_p)
    pub g: Point,
}

impl Curve {
    pub fn is_non_singular(p: u64, a: u64, b: u64) -> bool {
        let a3 = mul_mod(mul_mod(a, a, p), a, p);
        let b2 = mul_mod(b, b, p);
        let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
        disc != 0
    }

    pub fn on_curve_raw(p: u64, a: u64, b: u64, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                if x >= p || y >= p {
                    return false;
                }
                let lhs = mul_mod(y, y, p);
                let rhs = add_mod(
                    add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
                    b,
                    p,
                );
                lhs == rhs
            }
        }
    }

    pub fn add_raw(p: u64, a: u64, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) | (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return Point::Infinity;
                    }
                    // Double
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, p), p), a, p);
                    let den = add_mod(y1, y1, p);
                    let inv = inv_mod(den, p).expect("non-zero 2y");
                    let lam = mul_mod(num, inv, p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let inv = inv_mod(den, p).expect("x1 != x2");
                    let lam = mul_mod(num, inv, p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn neg_raw(p: u64, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, p - y)
                }
            }
        }
    }

    pub fn mul_raw(p: u64, a: u64, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = Self::add_raw(p, a, acc, base);
            }
            base = Self::add_raw(p, a, base, base);
            k >>= 1;
        }
        acc
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        Self::add_raw(self.p, self.a, p1, p2)
    }

    pub fn mul(&self, k: u64, base: Point) -> Point {
        Self::mul_raw(self.p, self.a, k, base)
    }

    pub fn on_curve(&self, pt: Point) -> bool {
        Self::on_curve_raw(self.p, self.a, self.b, pt)
    }

    pub fn bit_len_p(&self) -> usize {
        (64 - self.p.leading_zeros()) as usize
    }
}

/// Exact exhaustive point count on E(F_p) for small primes `p <= 2000`.
pub fn exact_curve_order_small(p: u64, a: u64, b: u64) -> u64 {
    let mut count = 1u64; // point at infinity
    for x in 0..p {
        let rhs = add_mod(
            add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
            b,
            p,
        );
        if rhs == 0 {
            count += 1;
        } else if pow_mod(rhs, (p - 1) >> 1, p) == 1 {
            count += 2;
        }
    }
    count
}

fn find_random_point(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Point {
    loop {
        let x = rng.next_range(p);
        let rhs = add_mod(
            add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
            b,
            p,
        );
        if let Some(y) = sqrt_mod_prime(rhs, p) {
            let y_choice = if (rng.next_u64() & 1) == 1 && y != 0 {
                p - y
            } else {
                y
            };
            return Point::Affine(x, y_choice);
        }
    }
}

/// Certify a prime-order curve via Shanks-Mestre BSGS in the Hasse interval.
/// Returns `Some((N, G))` if `#E(F_p) = N` is prime (certified uniquely in the Hasse interval) and `G` is a generator.
pub fn certify_prime_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    let pt = find_random_point(p, a, b, rng);
    let two_sqrt_p = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
    let lo = (p + 1).saturating_sub(two_sqrt_p);
    let hi = p + 1 + two_sqrt_p;
    let span = hi - lo + 1;
    let m = ((span as f64).sqrt().ceil() as u64).max(2);

    // Baby steps: j*pt for j in 0..m
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Infinity;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = Curve::add_raw(p, a, cur, pt);
    }
    let m_pt = cur; // m * pt
    let neg_m_pt = Curve::neg_raw(p, m_pt);

    // Giant steps: find all k in [lo, hi] such that k * pt == O
    // Write k = lo + i*m + j => (lo + i*m)*pt == -j*pt => (lo + i*m)*pt + j*pt == O
    // Equivalently, check cur_g = lo*pt + i*m*pt; if (-cur_g) is in baby table with j, then (lo + i*m + j)*pt == O!
    let mut candidates = Vec::new();
    let max_i = span / m + 1;
    let mut cur_g = Curve::mul_raw(p, a, lo, pt);
    for i in 0..=max_i {
        let target = Curve::neg_raw(p, cur_g);
        if let Some(&j) = baby.get(&target) {
            let k = lo + i * m + j;
            if k >= lo && k <= hi && Curve::mul_raw(p, a, k, pt) == Point::Infinity {
                candidates.push(k);
            }
        }
        cur_g = Curve::add_raw(p, a, cur_g, m_pt);
    }
    let _ = neg_m_pt;
    candidates.sort_unstable();
    candidates.dedup();
    if candidates.len() != 1 {
        return None;
    }
    let order = candidates[0];
    if !is_prime_u64(order) || order == p {
        // Reject anomalous curves (N == p) as well as composite orders.
        return None;
    }
    if Curve::mul_raw(p, a, order, pt) != Point::Infinity {
        return None;
    }
    Some((order, pt))
}

/// Generate a deterministic prime of exact bit length `bits` in `[3 * 2^(bits-2), 2^bits - 1]`,
/// matching standard cryptographic primes (e.g. secp256k1, P-256) so the MSB bit is non-degenerate.
pub fn random_prime_bits(bits: usize, rng: &mut SplitMix64) -> u64 {
    assert!((4..=60).contains(&bits));
    let lo = 3u64 << (bits - 2);
    let span = 1u64 << (bits - 2);
    loop {
        let cand = (lo + rng.next_range(span)) | 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Generate a deterministic prime-order non-anomalous curve of bit length `bits`.
pub fn gen_prime_order_curve(bits: usize, rng: &mut SplitMix64) -> Curve {
    loop {
        let p = random_prime_bits(bits, rng);
        for _ in 0..64 {
            let a = 1 + rng.next_range(p - 1);
            let b = 1 + rng.next_range(p - 1);
            if !Curve::is_non_singular(p, a, b) {
                continue;
            }
            if let Some((n, g)) = certify_prime_order_bsgs(p, a, b, rng) {
                let curve = Curve { p, a, b, n, g };
                assert!(curve.on_curve(g));
                return curve;
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub s_rho: f64,
}

/// Live W=16 negation Pollard rho solver with O(1) RAM (Floyd cycle detection) and exact verification.
pub fn pollard_rho_w16(curve: &Curve, q: Point, walk_width: usize, rng: &mut SplitMix64) -> RhoSolveResult {
    let p = curve.p;
    let n = curve.n;
    let mut total_ops = 0u64;

    loop {
        // Build W-branch additive step table S_j = [u_j]G + [v_j]Q
        let mut step_u = Vec::with_capacity(walk_width);
        let mut step_v = Vec::with_capacity(walk_width);
        let mut step_pt = Vec::with_capacity(walk_width);
        for _ in 0..walk_width {
            let u = 1 + rng.next_range(n - 1);
            let v = 1 + rng.next_range(n - 1);
            let pt = curve.add(curve.mul(u, curve.g), curve.mul(v, q));
            step_u.push(u);
            step_v.push(v);
            step_pt.push(pt);
        }

        // Stateless 2-cycle-free negation walk F(R):
        // Canonicalizes y <= p - y (halving state space by factor 2 -> sqrt(2) speedup).
        // If canon(R + S_j) flips sign AND lands in the same partition bucket j (which would
        // bounce straight back to -R == R on the next step), deterministically advance j -> (j+1) % W.
        // Because the choice depends solely on R, F(R) remains strictly stateless for O(1)-RAM Floyd detection.
        let step_fn = |pt: Point, a: u64, b: u64, ops: &mut u64| -> (Point, u64, u64) {
            let base_idx = match pt {
                Point::Infinity => 0usize,
                Point::Affine(x, _) => (x as usize) % walk_width,
            };
            for offset in 0..walk_width {
                let idx = (base_idx + offset) % walk_width;
                let cand_pt = curve.add(pt, step_pt[idx]);
                *ops += 1;
                let (canon_pt, flipped) = match cand_pt {
                    Point::Affine(nx, ny) if ny > p - ny => (Point::Affine(nx, p - ny), true),
                    other => (other, false),
                };
                let next_base = match canon_pt {
                    Point::Infinity => 0usize,
                    Point::Affine(nx, _) => (nx as usize) % walk_width,
                };
                if !(flipped && next_base == idx) || offset + 1 == walk_width {
                    let raw_a = add_mod(a, step_u[idx], n);
                    let raw_b = add_mod(b, step_v[idx], n);
                    return if flipped {
                        (
                            canon_pt,
                            if raw_a == 0 { 0 } else { n - raw_a },
                            if raw_b == 0 { 0 } else { n - raw_b },
                        )
                    } else {
                        (canon_pt, raw_a, raw_b)
                    };
                }
            }
            unreachable!("loop always returns on last offset")
        };

        let raw_a0 = 1 + rng.next_range(n - 1);
        let raw_b0 = 1 + rng.next_range(n - 1);
        let raw_p0 = curve.add(curve.mul(raw_a0, curve.g), curve.mul(raw_b0, q));
        let (p0, a0, b0) = match raw_p0 {
            Point::Affine(x, y) if y > p - y => (Point::Affine(x, p - y), n - raw_a0, n - raw_b0),
            other => (other, raw_a0, raw_b0),
        };

        // O(1)-RAM Brent cycle detection (1 step per iteration instead of Floyd's 3).
        let mut tx = p0;
        let mut ta = a0;
        let mut tb = b0;
        let mut hx = p0;
        let mut ha = a0;
        let mut hb = b0;

        let walk_cap = ((24.0 * (n as f64).sqrt()) as u64).max(256);
        let mut power = 1u64;
        let mut lam = 0u64;
        let mut found_k = None;
        for _ in 0..walk_cap {
            if lam == power {
                tx = hx;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let (nhx, nha, nhb) = step_fn(hx, ha, hb, &mut total_ops);
            hx = nhx;
            ha = nha;
            hb = nhb;
            lam += 1;

            if tx == hx {
                let db = sub_mod(hb, tb, n);
                if db != 0 {
                    let da = sub_mod(ta, ha, n);
                    let k = mul_mod(da, inv_mod(db, n).expect("prime order"), n);
                    if curve.mul(k, curve.g) == q {
                        found_k = Some(k);
                        break;
                    }
                    let k_neg = if k == 0 { 0 } else { n - k };
                    if curve.mul(k_neg, curve.g) == q {
                        found_k = Some(k_neg);
                        break;
                    }
                }
                break;
            }
        }

        if let Some(k) = found_k {
            let verified = curve.mul(k, curve.g) == q;
            let s_rho = (total_ops as f64) / (n as f64).sqrt();
            return RhoSolveResult {
                k_recovered: k,
                verified,
                group_ops: total_ops,
                s_rho,
            };
        }
    }
}
