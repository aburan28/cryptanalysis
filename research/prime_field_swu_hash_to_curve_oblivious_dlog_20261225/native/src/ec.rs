//! Exact prime-field arithmetic (with op counting), deterministic primality,
//! short-Weierstrass prime-order elliptic curves E(F_p), BSGS point counting,
//! and O(1)-RAM cycle-free W=16 negation Pollard rho.

use crate::prng::SplitMix64;
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldOps {
    pub muls: u64,
    pub adds: u64,
    pub invs: u64,
}

impl FieldOps {
    pub fn total(&self) -> u64 {
        self.muls + self.adds + self.invs
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (p as u128)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn neg_mod(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn pow_mod_counted(mut base: u64, mut exp: u64, p: u64, ops: &mut FieldOps) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod(res, base, p);
            ops.muls += 1;
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod(base, base, p);
            ops.muls += 1;
        }
    }
    res
}

pub fn pow_mod(base: u64, exp: u64, p: u64) -> u64 {
    let mut ops = FieldOps::default();
    pow_mod_counted(base, exp, p, &mut ops)
}

/// Extended Euclidean modular inverse modulo prime `p` (returns `None` if `a % p == 0`).
pub fn inv_mod_counted(a: u64, p: u64, ops: &mut FieldOps) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    ops.invs += 1;
    // Charge O(log p) steps via Fermat/EGCD; count exact EGCD iterations in muls for transparent O(log p) scaling.
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = a as i128;
    while new_r != 0 {
        let q = r / new_r;
        ops.muls += 1;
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

pub fn inv_mod(a: u64, p: u64) -> Option<u64> {
    let mut ops = FieldOps::default();
    inv_mod_counted(a, p, &mut ops)
}

/// Legendre symbol `(a / p) in {-1, 0, +1}` for odd prime `p`.
pub fn legendre_counted(a: u64, p: u64, ops: &mut FieldOps) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let e = pow_mod_counted(a, (p - 1) >> 1, p, ops);
    if e == 1 {
        1
    } else if e == p - 1 {
        -1
    } else {
        0
    }
}

pub fn legendre(a: u64, p: u64) -> i8 {
    let mut ops = FieldOps::default();
    legendre_counted(a, p, &mut ops)
}

/// Tonelli–Shanks square root mod odd prime `p` (returns `Some(r)` with `r^2 == a mod p` and `r % 2 == 0` when `r != 0`).
pub fn sqrt_mod_counted(a: u64, p: u64, ops: &mut FieldOps) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre_counted(a, p, ops) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = pow_mod_counted(a, (p + 1) >> 2, p, ops);
        return Some(if r & 1 == 0 { r } else { p - r });
    }
    // Factor p - 1 = q * 2^s
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_counted(z, p, ops) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod_counted(z, q, p, ops);
    let mut t = pow_mod_counted(a, q, p, ops);
    let mut r = pow_mod_counted(a, (q + 1) >> 1, p, ops);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        ops.muls += 1;
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            ops.muls += 1;
            i += 1;
        }
        let b = pow_mod_counted(c, 1u64 << (m - i - 1), p, ops);
        m = i;
        c = mul_mod(b, b, p);
        ops.muls += 1;
        t = mul_mod(t, c, p);
        ops.muls += 1;
        r = mul_mod(r, b, p);
        ops.muls += 1;
    }
    Some(if r & 1 == 0 { r } else { p - r })
}

pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let mut ops = FieldOps::default();
    sqrt_mod_counted(a, p, &mut ops)
}

/// Deterministic Miller–Rabin primality test exact for all `u64`.
pub fn is_prime(n: u64) -> bool {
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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    'witness: for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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
                continue 'witness;
            }
        }
        return false;
    }
    true
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
    pub z: u64,
}

impl Curve {
    /// Evaluate `g(x) = x^3 + a*x + b mod p`.
    pub fn eval_g(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        let ax = mul_mod(self.a, x, self.p);
        add_mod(add_mod(x3, ax, self.p), self.b, self.p)
    }

    pub fn eval_g_counted(&self, x: u64, ops: &mut FieldOps) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        let ax = mul_mod(self.a, x, self.p);
        ops.muls += 3;
        ops.adds += 2;
        add_mod(add_mod(x3, ax, self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                mul_mod(y, y, self.p) == self.eval_g(x)
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, neg_mod(y, self.p)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Double
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, self.p), self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let lam = mul_mod(num, inv_mod(den, self.p).expect("y != 0"), self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x1, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let lam = mul_mod(num, inv_mod(den, self.p).expect("x1 != x2"), self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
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

    /// Canonicalize point under negation map `y <- min(y, p - y)`. Returns `(canon_pt, flipped)`.
    #[inline]
    pub fn canonicalize(&self, pt: Point) -> (Point, bool) {
        match pt {
            Point::Inf => (Point::Inf, false),
            Point::Affine(x, y) => {
                let ny = neg_mod(y, self.p);
                if ny < y {
                    (Point::Affine(x, ny), true)
                } else {
                    (Point::Affine(x, y), false)
                }
            }
        }
    }
}

/// Deterministic RFC-9380 `Z` selection for `y^2 = x^3 + a*x + b` (`a != 0, b != 0`):
/// 1. `Z` non-square mod `p`,
/// 2. `Z != -1 mod p`,
/// 3. `g(b / (Z * a))` is a square mod `p`,
/// 4. `(1 - 3*Z) / (1 + Z)` is a non-square mod `p` (guarantees `x_exc` has no B1/B2 preimages, locking fiber <= 4).
pub fn find_rfc9380_z(p: u64, a: u64, b: u64) -> Option<u64> {
    let a_inv = inv_mod(a, p)?;
    for offset in 2..p {
        let z = p - offset; // -2, -3, -4, ...
        if z == 0 || z == p - 1 {
            continue;
        }
        if legendre(z, p) != -1 {
            continue;
        }
        let za_inv = mul_mod(inv_mod(z, p)?, a_inv, p);
        let x_exc = mul_mod(b, za_inv, p);
        let x2 = mul_mod(x_exc, x_exc, p);
        let x3 = mul_mod(x2, x_exc, p);
        let gx_exc = add_mod(add_mod(x3, mul_mod(a, x_exc, p), p), b, p);
        if legendre(gx_exc, p) != 1 {
            continue;
        }
        // Check (1 - 3*Z) / (1 + Z) is a non-square
        let num = sub_mod(1, mul_mod(3, z, p), p);
        let den = add_mod(1, z, p);
        let Some(den_inv) = inv_mod(den, p) else {
            continue;
        };
        let disc_exc = mul_mod(num, den_inv, p);
        if legendre(disc_exc, p) == -1 {
            return Some(z);
        }
    }
    None
}

/// Exact `#E(F_p)` by direct summation of `1 + Legendre(g(x))` for small `p <= 2048`.
pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
    let mut count = 1i64 + p as i64;
    for x in 0..p {
        let x2 = mul_mod(x, x, p);
        let x3 = mul_mod(x2, x, p);
        let gx = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
        count += legendre(gx, p) as i64;
    }
    count as u64
}

/// Fast exact order of a point in the Hasse interval via BSGS, confirming primality of `#E(F_p)`.
fn find_prime_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    // Check discriminant 4a^3 + 27b^2 != 0 mod p
    let a3 = mul_mod(mul_mod(a, a, p), a, p);
    let b2 = mul_mod(b, b, p);
    if add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p) == 0 {
        return None;
    }
    let tmp = Curve {
        p,
        a,
        b,
        n: 0,
        g: Point::Inf,
        z: 0,
    };
    // Find a random affine point on E
    let mut pt = Point::Inf;
    for _ in 0..64 {
        let x = rng.gen_range(p);
        let gx = tmp.eval_g(x);
        if gx != 0 {
            if let Some(y) = sqrt_mod(gx, p) {
                pt = Point::Affine(x, y);
                break;
            }
        }
    }
    if pt == Point::Inf {
        return None;
    }
    let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 1;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let width = hi - lo + 1;
    let m = (width as f64).sqrt().ceil() as u64 + 1;

    // Baby steps: -j * pt -> j for j in 0..m, so (lo + i*m)*pt == -j*pt => (lo + i*m + j)*pt == Inf
    let mut table: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        table.entry(tmp.neg(cur)).or_insert(j);
        cur = tmp.add(cur, pt);
    }
    // Giant step: +m * pt
    let giant = cur;
    let mut gamma = tmp.scalar_mul(lo, pt);
    let mut hits = Vec::new();
    for i in 0..=m {
        if let Some(&j) = table.get(&gamma) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi {
                hits.push(cand);
            }
        }
        gamma = tmp.add(gamma, giant);
    }
    if hits.len() != 1 {
        return None;
    }
    let n = hits[0];
    if !is_prime(n) || n == p || n == p - 1 {
        return None;
    }
    // Verify with a second independent point that #E(F_p) == n
    for _ in 0..32 {
        let x = rng.gen_range(p);
        let gx = tmp.eval_g(x);
        if gx != 0 {
            if let Some(y) = sqrt_mod(gx, p) {
                let pt2 = Point::Affine(x, y);
                if tmp.scalar_mul(n, pt2) != Point::Inf {
                    return None;
                }
                break;
            }
        }
    }
    Some((n, pt))
}

/// Generate a deterministic prime-order curve with `bits`-bit prime `p`, `a != 0, b != 0`, and valid RFC-9380 `Z`.
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    assert!((8..=24).contains(&bits));
    let lo_p = (1u64 << (bits - 1)) | 1;
    let hi_p = (1u64 << bits) - 1;
    loop {
        let mut p = rng.gen_range_inclusive(lo_p, hi_p) | 1;
        while p <= hi_p && !is_prime(p) {
            p += 2;
        }
        if p > hi_p {
            continue;
        }
        for _ in 0..24 {
            let a = rng.gen_range_inclusive(1, p - 1);
            let b = rng.gen_range_inclusive(1, p - 1);
            let Some((n, g)) = find_prime_order_bsgs(p, a, b, rng) else {
                continue;
            };
            let Some(z) = find_rfc9380_z(p, a, b) else {
                continue;
            };
            let curve = Curve { p, a, b, n, g, z };
            debug_assert!(curve.is_on_curve(g));
            debug_assert_eq!(curve.scalar_mul(n, g), Point::Inf);
            return curve;
        }
    }
}

/// Generate `count` distinct small prime-order curves with `p in [p_min, p_max]`, `a != 0, b != 0`, and RFC-9380 `Z`.
pub fn generate_small_prime_order_curves(
    count: usize,
    p_min: u64,
    p_max: u64,
    rng: &mut SplitMix64,
) -> Vec<Curve> {
    let mut primes: Vec<u64> = (p_min..=p_max).filter(|&x| is_prime(x)).collect();
    // Deterministic Fisher-Yates shuffle
    for i in (1..primes.len()).rev() {
        let j = rng.gen_range((i + 1) as u64) as usize;
        primes.swap(i, j);
    }
    let mut out = Vec::with_capacity(count);
    for p in primes {
        if out.len() >= count {
            break;
        }
        for _ in 0..64 {
            let a = rng.gen_range_inclusive(1, p - 1);
            let b = rng.gen_range_inclusive(1, p - 1);
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            if add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p) == 0 {
                continue;
            }
            let n = count_points_exact(p, a, b);
            if !is_prime(n) || n == p || n == p - 1 {
                continue;
            }
            let Some(z) = find_rfc9380_z(p, a, b) else {
                continue;
            };
            let tmp = Curve {
                p,
                a,
                b,
                n,
                g: Point::Inf,
                z,
            };
            let mut g = Point::Inf;
            for x in 0..p {
                if let Some(y) = sqrt_mod(tmp.eval_g(x), p) {
                    if y != 0 {
                        g = Point::Affine(x, y);
                        break;
                    }
                }
            }
            if g != Point::Inf && tmp.scalar_mul(n, g) == Point::Inf {
                out.push(Curve { p, a, b, n, g, z });
                break;
            }
        }
    }
    assert_eq!(out.len(), count);
    out
}

/// Result of an E2E `W=16` negation Pollard rho ECDLP solve.
#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub ec_ops: u64,
    pub restarts: u64,
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

#[inline]
fn partition_bucket(pt: Point, width: usize) -> usize {
    match pt {
        Point::Inf => 0,
        Point::Affine(x, _) => {
            ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 48) as usize) % width
        }
    }
}

/// Memoryless cycle-free `W`-walk negation Pollard rho in `O(1)` RAM using Brent's cycle detector.
pub fn negation_pollard_rho(
    curve: &Curve,
    target: Point,
    width: usize,
    rng: &mut SplitMix64,
) -> RhoResult {
    if target == Point::Inf {
        return RhoResult {
            recovered_k: 0,
            verified: true,
            ec_ops: 0,
            restarts: 0,
        };
    }
    let mut ec_ops = 0u64;
    let mut restarts = 0u64;

    loop {
        // Precompute W = 16 pseudorandom step points R_i = [u_i]G + [v_i]Q (O(1) RAM: W entries)
        let mut steps_pt = Vec::with_capacity(width);
        let mut steps_u = Vec::with_capacity(width);
        let mut steps_v = Vec::with_capacity(width);
        for _ in 0..width {
            let u = rng.gen_range_inclusive(1, curve.n - 1);
            let v = rng.gen_range_inclusive(1, curve.n - 1);
            let r = curve.add(curve.scalar_mul(u, curve.g), curve.scalar_mul(v, target));
            steps_pt.push(r);
            steps_u.push(u);
            steps_v.push(v);
        }

        // Memoryless cycle-free negation step on E(F_p)/{±1}:
        // Add R_idx; if sign flips and lands back in bucket idx (fruitless 2-cycle), double 2*P instead.
        let step_fn = |st: WalkState, ops: &mut u64| -> WalkState {
            let idx = partition_bucket(st.pt, width);
            let raw = curve.add(st.pt, steps_pt[idx]);
            *ops += 1;
            let (canon, flipped) = curve.canonicalize(raw);
            if flipped && partition_bucket(canon, width) == idx {
                let dbl = curve.add(st.pt, st.pt);
                *ops += 1;
                let (dcanon, dflip) = curve.canonicalize(dbl);
                let mut na = add_mod(st.a, st.a, curve.n);
                let mut nb = add_mod(st.b, st.b, curve.n);
                if dflip {
                    na = neg_mod(na, curve.n);
                    nb = neg_mod(nb, curve.n);
                }
                return WalkState {
                    pt: dcanon,
                    a: na,
                    b: nb,
                };
            }
            let mut na = add_mod(st.a, steps_u[idx], curve.n);
            let mut nb = add_mod(st.b, steps_v[idx], curve.n);
            if flipped {
                na = neg_mod(na, curve.n);
                nb = neg_mod(nb, curve.n);
            }
            WalkState {
                pt: canon,
                a: na,
                b: nb,
            }
        };

        let a0 = rng.gen_range_inclusive(1, curve.n - 1);
        let b0 = rng.gen_range_inclusive(1, curve.n - 1);
        let raw0 = curve.add(curve.scalar_mul(a0, curve.g), curve.scalar_mul(b0, target));
        let (p0, flip0) = curve.canonicalize(raw0);
        let start = WalkState {
            pt: p0,
            a: if flip0 { neg_mod(a0, curve.n) } else { a0 },
            b: if flip0 { neg_mod(b0, curve.n) } else { b0 },
        };

        // Brent's cycle-finding algorithm in O(1) RAM
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tortoise = start;
        let mut hare = step_fn(start, &mut ec_ops);
        let max_steps = 16 * ((curve.n as f64).sqrt().ceil() as u64 + 32);
        let mut steps_taken = 1u64;

        while tortoise.pt != hare.pt && steps_taken < max_steps {
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare, &mut ec_ops);
            lam += 1;
            steps_taken += 1;
        }

        if tortoise.pt == hare.pt {
            for &sign in &[1u64, curve.n - 1] {
                let ha = mul_mod(hare.a, sign, curve.n);
                let hb = mul_mod(hare.b, sign, curve.n);
                let num = sub_mod(tortoise.a, ha, curve.n);
                let den = sub_mod(hb, tortoise.b, curve.n);
                if den != 0 {
                    if let Some(den_inv) = inv_mod(den, curve.n) {
                        let k_cand = mul_mod(num, den_inv, curve.n);
                        if curve.scalar_mul(k_cand, curve.g) == target {
                            return RhoResult {
                                recovered_k: k_cand,
                                verified: true,
                                ec_ops,
                                restarts,
                            };
                        }
                    }
                }
            }
        }
        restarts += 1;
    }
}
