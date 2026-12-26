#![forbid(unsafe_code)]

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

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        debug_assert!(lo < hi_excl);
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }
}

/// Basic exact modular arithmetic on `u64` using `u128` intermediates (no overflow for any `m <= u64::MAX`).
#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) + (b as u128)) % (m as u128)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, m);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod(base, base, m);
        }
    }
    acc
}

/// Binary exponentiation counting exact modular squarings and non-squaring multiplications.
pub fn pow_mod_counted(mut base: u64, mut exp: u64, m: u64) -> (u64, u64, u64) {
    if m == 1 {
        return (0, 0, 0);
    }
    let mut acc = 1u64;
    let mut sq = 0u64;
    let mut muls = 0u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, m);
            muls += 1;
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod(base, base, m);
            sq += 1;
        }
    }
    (acc, sq, muls)
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Extended Euclidean modular inverse `a^{-1} mod m` (returns `None` if `gcd(a, m) != 1`).
pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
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

/// Deterministic Miller-Rabin primality test exact for all 64-bit unsigned integers.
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
    let d = (n - 1) >> (n - 1).trailing_zeros();
    let s = (n - 1).trailing_zeros();
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    'witness: for &a_raw in &BASES {
        let a = a_raw % n;
        if a == 0 {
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

pub fn random_prime_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    assert!((3..=62).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let mask = (1u64 << bits) - 1;
    loop {
        let cand = ((rng.next_u64() & mask) | lo) | 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Exact prime factorization for `n >= 2` (fast for `n <= 2^40`).
pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

/// Exact multiplicative order of `a` in `(Z/nZ)^*` for prime `n`.
pub fn ord_mod_prime(a: u64, n: u64) -> u64 {
    assert!(is_prime_u64(n) && !a.is_multiple_of(n));
    let mut ord = n - 1;
    let facs = factor_u64(n - 1);
    for (q, _) in facs {
        while ord.is_multiple_of(q) && pow_mod(a, ord / q, n) == 1 {
            ord /= q;
        }
    }
    ord
}

/// Exact Legendre symbol `(2 / n)` for odd prime `n`.
pub fn legendre_2(n: u64) -> i32 {
    match n % 8 {
        1 | 7 => 1,
        3 | 5 => -1,
        _ => 0,
    }
}

/// Integer floor square root.
pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    while ((x + 1) as u128) * ((x + 1) as u128) <= n as u128 {
        x += 1;
    }
    x
}

/// Derive a deterministic `bits`-bit odd prime challenge from a transcript digest.
pub fn derive_prime_challenge(seed_words: &[u64], bits: u32) -> u64 {
    let mut h = 0xD6E8_FEB8_6659_FD93u64;
    for &w in seed_words {
        h ^= w.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        h = h.rotate_left(27).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    }
    let mut rng = SplitMix64::new(h);
    random_prime_bits(bits, &mut rng)
}

/// Derive a deterministic `bits`-bit odd Pietrzak challenge `r_i >= 3`.
pub fn derive_pietrzak_challenge(seed_words: &[u64], bits: u32) -> u64 {
    let mut h = 0xA076_1D64_78BD_642Fu64;
    for &w in seed_words {
        h ^= w.wrapping_mul(0xE703_7ED1_A0B4_28DB);
        h = h.rotate_left(31).wrapping_mul(0x94D0_49BB_1331_11EB);
    }
    let mut rng = SplitMix64::new(h);
    let mask = (1u64 << bits) - 1;
    let lo = 1u64 << (bits - 1);
    ((rng.next_u64() & mask) | lo) | 1
}

// ============================================================================
// PANEL 1: UNKNOWN-ORDER RSA WESOLOWSKI & PIETRZAK VDF + MILLER FACTORING
// ============================================================================

#[derive(Clone, Debug)]
pub struct RsaInstance {
    pub bits: u32,
    pub p: u64,
    pub q: u64,
    pub m: u64,
    pub phi: u64,
    pub g: u64,
}

pub fn generate_rsa_instance(
    bits: u32,
    mod_rng: &mut SplitMix64,
    base_rng: &mut SplitMix64,
) -> RsaInstance {
    assert!((16..=60).contains(&bits));
    let p_bits = bits / 2;
    let q_bits = bits - p_bits;
    let (p, q, m) = loop {
        let p = random_prime_bits(p_bits, mod_rng);
        let q = random_prime_bits(q_bits, mod_rng);
        if p == q {
            continue;
        }
        let m = p * q;
        let actual_bits = 64 - m.leading_zeros();
        if actual_bits == bits || actual_bits + 1 == bits {
            let (p_lo, q_hi) = if p < q { (p, q) } else { (q, p) };
            break (p_lo, q_hi, m);
        }
    };
    let phi = (p - 1) * (q - 1);
    let g = loop {
        let cand = base_rng.gen_range(3, m - 2);
        if gcd_u64(cand, m) == 1 && mul_mod(cand, cand, m) != 1 {
            break cand;
        }
    };
    RsaInstance {
        bits,
        p,
        q,
        m,
        phi,
        g,
    }
}

/// Exact sequential squaring `g^{2^t} mod m`. Returns `(y, squarings)`.
pub fn rsa_seq_squaring(g: u64, t: u64, m: u64) -> (u64, u64) {
    let mut y = g % m;
    for _ in 0..t {
        y = mul_mod(y, y, m);
    }
    (y, t)
}

/// Exact streaming Wesolowski prover in `Z/mZ` without big integers:
/// computes `pi = g^{floor(2^t / ell)} mod m` and `r = 2^t mod ell`.
pub fn rsa_wesolowski_prove(g: u64, t: u64, ell: u64, m: u64) -> (u64, u64, u64) {
    let mut r = 1u64 % ell;
    let mut pi = 1u64;
    let mut ops = 0u64;
    let g_mod = g % m;
    for _ in 0..t {
        let two_r = (r as u128) << 1;
        let b = (two_r / (ell as u128)) as u64;
        r = (two_r % (ell as u128)) as u64;
        pi = mul_mod(pi, pi, m);
        ops += 1;
        if b == 1 {
            pi = mul_mod(pi, g_mod, m);
            ops += 1;
        }
    }
    (pi, r, ops)
}

/// Exact Wesolowski verifier: checks `pi^ell * g^{2^t mod ell} == y (mod m)`.
pub fn rsa_wesolowski_verify(g: u64, y: u64, pi: u64, ell: u64, t: u64, m: u64) -> (bool, u64) {
    let (r, r_sq, r_mul) = pow_mod_counted(2, t, ell);
    let (p1, sq1, mul1) = pow_mod_counted(pi, ell, m);
    let (p2, sq2, mul2) = pow_mod_counted(g, r, m);
    let lhs = mul_mod(p1, p2, m);
    let ops = r_sq + r_mul + sq1 + mul1 + sq2 + mul2 + 1;
    (lhs == y % m, ops)
}

/// Exact Pietrzak recursive halving prover (`rounds = log2(t)` rounds).
pub fn rsa_pietrzak_prove(
    g: u64,
    y: u64,
    t: u64,
    rounds: u32,
    chal_bits: u32,
    m: u64,
) -> (Vec<u64>, u64) {
    assert_eq!(t, 1u64 << rounds);
    let mut x_cur = g % m;
    let mut y_cur = y % m;
    let mut t_cur = t;
    let mut mus = Vec::with_capacity(rounds as usize);
    let mut ops = 0u64;
    for round in 0..rounds {
        let half = t_cur >> 1;
        let (mu, sq_ops) = rsa_seq_squaring(x_cur, half, m);
        ops += sq_ops;
        mus.push(mu);
        let r = derive_pietrzak_challenge(&[m, x_cur, y_cur, mu, round as u64], chal_bits);
        let (xr, sq1, m1) = pow_mod_counted(x_cur, r, m);
        let (mur, sq2, m2) = pow_mod_counted(mu, r, m);
        x_cur = mul_mod(xr, mu, m);
        y_cur = mul_mod(mur, y_cur, m);
        ops += sq1 + m1 + sq2 + m2 + 2;
        t_cur = half;
    }
    (mus, ops)
}

/// Exact Pietrzak recursive halving verifier (`O(log T)` group ops).
pub fn rsa_pietrzak_verify(
    g: u64,
    y: u64,
    mus: &[u64],
    chal_bits: u32,
    m: u64,
) -> (bool, u64) {
    let mut x_cur = g % m;
    let mut y_cur = y % m;
    let mut ops = 0u64;
    for (round, &mu) in mus.iter().enumerate() {
        let r = derive_pietrzak_challenge(&[m, x_cur, y_cur, mu, round as u64], chal_bits);
        let (xr, sq1, m1) = pow_mod_counted(x_cur, r, m);
        let (mur, sq2, m2) = pow_mod_counted(mu, r, m);
        x_cur = mul_mod(xr, mu, m);
        y_cur = mul_mod(mur, y_cur, m);
        ops += sq1 + m1 + sq2 + m2 + 2;
    }
    let lhs = mul_mod(x_cur, x_cur, m);
    ops += 1;
    (lhs == y_cur, ops)
}

/// Trapdoor RSA fast-forwarding + trapdoor Wesolowski proof via `phi(M)`.
/// Returns `(y_fast, pi_fast, eval_sq, eval_total_ops, weso_total_ops)`.
pub fn rsa_trapdoor_vdf(
    g: u64,
    t: u64,
    ell: u64,
    m: u64,
    phi: u64,
) -> (u64, u64, u64, u64, u64) {
    let (e_phi, e_sq, e_m) = pow_mod_counted(2, t, phi);
    let (y_fast, y_sq, y_m) = pow_mod_counted(g, e_phi, m);
    let (r, r_sq, r_m) = pow_mod_counted(2, t, ell);
    let num = sub_mod(e_phi, r % phi, phi);
    let pi_fast_ops = if let Some(inv_ell) = mod_inv(ell % phi, phi) {
        let q_phi = mul_mod(num, inv_ell, phi);
        let (pi_f, p_sq, p_m) = pow_mod_counted(g, q_phi, m);
        (pi_f, r_sq + r_m + p_sq + p_m + 2)
    } else {
        (0, 0)
    };
    let eval_total = e_sq + e_m + y_sq + y_m;
    (y_fast, pi_fast_ops.0, y_sq, eval_total, pi_fast_ops.1)
}

/// Miller's `O(1)`-trial randomized factoring from an even multiple `L = phi(M)` of the group order.
pub fn miller_factor_from_order(m: u64, l: u64, rng: &mut SplitMix64) -> Option<(u64, u64, u64)> {
    let s = l.trailing_zeros();
    let d = l >> s;
    for trial in 1..=256u64 {
        let a = rng.gen_range(2, m - 1);
        let g = gcd_u64(a, m);
        if g > 1 && g < m {
            let other = m / g;
            let (p_rec, q_rec) = if g < other { (g, other) } else { (other, g) };
            return Some((p_rec, q_rec, trial));
        }
        let mut x = pow_mod(a, d, m);
        if x == 1 || x == m - 1 {
            continue;
        }
        for _ in 0..s {
            let x_next = mul_mod(x, x, m);
            if x_next == 1 {
                if x != 1 && x != m - 1 {
                    let f = gcd_u64(x - 1, m);
                    if f > 1 && f < m {
                        let other = m / f;
                        let (p_rec, q_rec) = if f < other { (f, other) } else { (other, f) };
                        return Some((p_rec, q_rec, trial));
                    }
                }
                break;
            }
            if x_next == m - 1 {
                break;
            }
            x = x_next;
        }
    }
    None
}

// ============================================================================
// ELLIPTIC CURVE E(F_p): y^2 = x^3 + a*x + b (EXACT AFFINE & JACOBIAN)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Point {
    pub inf: bool,
    pub x: u64,
    pub y: u64,
}

impl Point {
    pub const INF: Point = Point {
        inf: true,
        x: 0,
        y: 0,
    };

    pub fn new(x: u64, y: u64) -> Self {
        Self { inf: false, x, y }
    }
}

#[derive(Clone, Copy, Debug)]
struct JacPoint {
    x: u64,
    y: u64,
    z: u64,
}

impl JacPoint {
    const INF: JacPoint = JacPoint { x: 1, y: 1, z: 0 };

    #[inline]
    fn from_affine(p: Point) -> Self {
        if p.inf {
            Self::INF
        } else {
            Self {
                x: p.x,
                y: p.y,
                z: 1,
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct PrimeCurve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
}

impl PrimeCurve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = mul_mod(pt.y, pt.y, self.p);
        let x2 = mul_mod(pt.x, pt.x, self.p);
        let x3 = mul_mod(x2, pt.x, self.p);
        let ax = mul_mod(self.a, pt.x, self.p);
        let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
        lhs == rhs
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            Point::new(pt.x, self.p - pt.y)
        }
    }

    pub fn add_affine(&self, p1: Point, p2: Point) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if add_mod(p1.y, p2.y, self.p) == 0 {
                return Point::INF;
            }
            return self.dbl_affine(p1);
        }
        let dy = sub_mod(p2.y, p1.y, self.p);
        let dx = sub_mod(p2.x, p1.x, self.p);
        let inv_dx = mod_inv(dx, self.p).expect("prime field inversion");
        let lam = mul_mod(dy, inv_dx, self.p);
        let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), p1.x, self.p), p2.x, self.p);
        let y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, self.p), self.p), p1.y, self.p);
        Point::new(x3, y3)
    }

    pub fn dbl_affine(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            return Point::INF;
        }
        let x2 = mul_mod(pt.x, pt.x, self.p);
        let num = add_mod(add_mod(add_mod(x2, x2, self.p), x2, self.p), self.a, self.p);
        let den = add_mod(pt.y, pt.y, self.p);
        let inv_den = mod_inv(den, self.p).expect("prime field inversion");
        let lam = mul_mod(num, inv_den, self.p);
        let x3 = sub_mod(mul_mod(lam, lam, self.p), add_mod(pt.x, pt.x, self.p), self.p);
        let y3 = sub_mod(mul_mod(lam, sub_mod(pt.x, x3, self.p), self.p), pt.y, self.p);
        Point::new(x3, y3)
    }

    #[inline]
    fn dbl_jac(&self, pt: JacPoint) -> JacPoint {
        if pt.z == 0 || pt.y == 0 {
            return JacPoint::INF;
        }
        let p = self.p;
        let x = pt.x;
        let y = pt.y;
        let z = pt.z;
        let y2 = mul_mod(y, y, p);
        let s = mul_mod(4, mul_mod(x, y2, p), p);
        let z2 = mul_mod(z, z, p);
        let z4 = mul_mod(z2, z2, p);
        let m = add_mod(mul_mod(3, mul_mod(x, x, p), p), mul_mod(self.a, z4, p), p);
        let x3 = sub_mod(mul_mod(m, m, p), add_mod(s, s, p), p);
        let y4 = mul_mod(y2, y2, p);
        let y3 = sub_mod(mul_mod(m, sub_mod(s, x3, p), p), mul_mod(8, y4, p), p);
        let z3 = mul_mod(2, mul_mod(y, z, p), p);
        JacPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    #[inline]
    fn add_jac_mixed(&self, p1: JacPoint, p2: Point) -> JacPoint {
        if p2.inf {
            return p1;
        }
        if p1.z == 0 {
            return JacPoint::from_affine(p2);
        }
        let p = self.p;
        let z1z1 = mul_mod(p1.z, p1.z, p);
        let u2 = mul_mod(p2.x, z1z1, p);
        let s2 = mul_mod(p2.y, mul_mod(p1.z, z1z1, p), p);
        if p1.x == u2 {
            if p1.y == s2 {
                return self.dbl_jac(p1);
            }
            return JacPoint::INF;
        }
        let h = sub_mod(u2, p1.x, p);
        let hh = mul_mod(h, h, p);
        let hhh = mul_mod(h, hh, p);
        let r = sub_mod(s2, p1.y, p);
        let v = mul_mod(p1.x, hh, p);
        let x3 = sub_mod(sub_mod(mul_mod(r, r, p), hhh, p), add_mod(v, v, p), p);
        let y3 = sub_mod(
            mul_mod(r, sub_mod(v, x3, p), p),
            mul_mod(p1.y, hhh, p),
            p,
        );
        let z3 = mul_mod(p1.z, h, p);
        JacPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    #[inline]
    fn to_affine(&self, pt: JacPoint) -> Point {
        if pt.z == 0 {
            return Point::INF;
        }
        let z_inv = mod_inv(pt.z, self.p).expect("prime field inversion");
        let z2 = mul_mod(z_inv, z_inv, self.p);
        let z3 = mul_mod(z2, z_inv, self.p);
        Point::new(mul_mod(pt.x, z2, self.p), mul_mod(pt.y, z3, self.p))
    }

    /// Double-and-add scalar multiplication `[k]P` returning `(result, ec_group_ops)`.
    pub fn scalar_mul_counted(&self, k: u64, pt: Point) -> (Point, u64) {
        if k == 0 || pt.inf {
            return (Point::INF, 0);
        }
        let bits = 64 - k.leading_zeros();
        let mut acc = JacPoint::INF;
        let mut ops = 0u64;
        for i in (0..bits).rev() {
            if acc.z != 0 {
                acc = self.dbl_jac(acc);
                ops += 1;
            }
            if ((k >> i) & 1) == 1 {
                if acc.z == 0 {
                    acc = JacPoint::from_affine(pt);
                } else {
                    acc = self.add_jac_mixed(acc, pt);
                    ops += 1;
                }
            }
        }
        (self.to_affine(acc), ops)
    }

    #[inline]
    pub fn scalar_mul(&self, k: u64, pt: Point) -> Point {
        self.scalar_mul_counted(k, pt).0
    }

    /// Exact sequential doubling `[2^t]P` in Jacobian coordinates (converted once at end).
    pub fn seq_doubling(&self, pt: Point, t: u64) -> (Point, u64) {
        let mut acc = JacPoint::from_affine(pt);
        for _ in 0..t {
            acc = self.dbl_jac(acc);
        }
        (self.to_affine(acc), t)
    }
}

/// Tonelli-Shanks square root modulo odd prime `p`.
pub fn sqrt_mod_prime(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if pow_mod(a, (p - 1) >> 1, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) >> 2, p));
    }
    let s = (p - 1).trailing_zeros();
    let q = (p - 1) >> s;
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

fn find_point_on_curve(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<Point> {
    for _ in 0..128 {
        let x = rng.gen_range(0, p);
        let rhs = add_mod(
            add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
            b,
            p,
        );
        if let Some(y) = sqrt_mod_prime(rhs, p) {
            if y != 0 {
                return Some(Point::new(x, y));
            }
        }
    }
    None
}

/// Exact BSGS in Hasse interval `[p+1-2*sqrt(p), p+1+2*sqrt(p)]` to determine if `#E(F_p)` is prime.
/// For `p >= 128`, if `E` has a point `P` whose exact order `N` lies in the Hasse interval and is prime
/// (with `N > (p + 1 + 2*sqrt(p)) / 2`), then `#E(F_p) = N` is provably unique and exact.
fn check_prime_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    let disc = add_mod(
        mul_mod(4, mul_mod(mul_mod(a, a, p), a, p), p),
        mul_mod(27, mul_mod(b, b, p), p),
        p,
    );
    if disc == 0 {
        return None;
    }
    let pt = find_point_on_curve(p, a, b, rng)?;
    let tmp = PrimeCurve {
        bits: 64 - p.leading_zeros(),
        p,
        a,
        b,
        n: 0,
        g: pt,
    };
    let bound = 2 * isqrt_u64(p) + 2;
    let m = isqrt_u64(2 * bound) + 1;
    let mut baby: HashMap<u64, Vec<(u64, u64)>> = HashMap::with_capacity(m as usize + 2);
    let mut cur = Point::INF;
    for j in 0..=m {
        if !cur.inf {
            baby.entry(cur.x).or_default().push((cur.y, j));
        } else {
            baby.entry(u64::MAX).or_default().push((0, j));
        }
        cur = tmp.add_affine(cur, pt);
    }
    let base_pt = tmp.scalar_mul(p + 1, pt);
    let giant_step = tmp.scalar_mul(m, pt);
    let neg_giant_step = tmp.neg(giant_step);
    let max_i = (bound / m) + 2;

    let mut pos = base_pt;
    let mut neg = base_pt;
    let mut candidate_n: Option<u64> = None;

    for i in 0..=max_i {
        // Test pos = [p+1 + i*m]P against ±[j]P => [p+1 + i*m ± j]P = O
        let check_list = if i == 0 {
            vec![(pos, true)]
        } else {
            vec![(pos, true), (neg, false)]
        };
        for (qpt, is_pos) in check_list {
            let key = if qpt.inf { u64::MAX } else { qpt.x };
            if let Some(entries) = baby.get(&key) {
                for &(by, j) in entries {
                    let sign_match: i64 = if qpt.inf {
                        0
                    } else if qpt.y == by {
                        -1
                    } else {
                        1
                    };
                    let offset: i64 = if is_pos {
                        (i * m) as i64 + sign_match * (j as i64)
                    } else {
                        -((i * m) as i64) + sign_match * (j as i64)
                    };
                    let cand_i = (p as i64) + 1 + offset;
                    if cand_i <= 3 {
                        continue;
                    }
                    let cand = cand_i as u64;
                    if cand.abs_diff(p + 1) <= bound
                        && is_prime_u64(cand)
                        && cand != p
                        && cand * 2 > p + 1 + bound
                        && tmp.scalar_mul(cand, pt).inf
                    {
                        candidate_n = Some(cand);
                        break;
                    }
                }
            }
            if candidate_n.is_some() {
                break;
            }
        }
        if candidate_n.is_some() {
            break;
        }
        pos = tmp.add_affine(pos, giant_step);
        neg = tmp.add_affine(neg, neg_giant_step);
    }

    let n = candidate_n?;
    // Verify a second independent point also has order dividing n (rules out any twist / coincidence)
    if let Some(pt2) = find_point_on_curve(p, a, b, rng) {
        if !tmp.scalar_mul(n, pt2).inf {
            return None;
        }
    }
    Some((n, pt))
}

pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> PrimeCurve {
    assert!((10..=30).contains(&bits));
    loop {
        let p = random_prime_bits(bits, rng);
        for _ in 0..24 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            if let Some((n, g)) = check_prime_order_bsgs(p, a, b, rng) {
                if 64 - n.leading_zeros() == bits {
                    return PrimeCurve { bits, p, a, b, n, g };
                }
            }
        }
    }
}

/// Generate a curve whose exact prime order is the Mersenne prime `N = 2^d - 1` (`d in {13, 17, 19}`),
/// so `ord_N(2) = d = O(log N)`.
pub fn generate_mersenne_order_curve(d: u32, rng: &mut SplitMix64) -> PrimeCurve {
    let n = (1u64 << d) - 1;
    assert!(is_prime_u64(n));
    let span = isqrt_u64(n);
    loop {
        let delta = rng.gen_range(2, span.max(4));
        let p = if (rng.next_u64() & 1) == 0 {
            n + delta
        } else {
            n - delta
        };
        if p == n || !is_prime_u64(p) {
            continue;
        }
        let bound = 2 * isqrt_u64(p);
        if n.abs_diff(p + 1) > bound {
            continue;
        }
        for _ in 0..64 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let disc = add_mod(
                mul_mod(4, mul_mod(mul_mod(a, a, p), a, p), p),
                mul_mod(27, mul_mod(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            if let Some(pt) = find_point_on_curve(p, a, b, rng) {
                let c = PrimeCurve {
                    bits: d,
                    p,
                    a,
                    b,
                    n,
                    g: pt,
                };
                if c.scalar_mul(n, pt).inf {
                    if let Some(pt2) = find_point_on_curve(p, a, b, rng) {
                        if c.scalar_mul(n, pt2).inf {
                            return c;
                        }
                    }
                }
            }
        }
    }
}

// ============================================================================
// PANEL 2A: KNOWN-ORDER E(F_p) VDF COLLAPSE & FORGERY
// ============================================================================

/// Honest streaming Wesolowski prover on `E(F_p)` (`O(T)` EC ops).
pub fn ec_wesolowski_prove_honest(
    curve: &PrimeCurve,
    base: Point,
    t: u64,
    ell: u64,
) -> (Point, u64, u64) {
    let mut r = 1u64 % ell;
    let mut pi = JacPoint::INF;
    let mut ops = 0u64;
    for _ in 0..t {
        let two_r = (r as u128) << 1;
        let b = (two_r / (ell as u128)) as u64;
        r = (two_r % (ell as u128)) as u64;
        if pi.z != 0 {
            pi = curve.dbl_jac(pi);
            ops += 1;
        }
        if b == 1 {
            if pi.z == 0 {
                pi = JacPoint::from_affine(base);
            } else {
                pi = curve.add_jac_mixed(pi, base);
                ops += 1;
            }
        }
    }
    (curve.to_affine(pi), r, ops)
}

/// Known-order `O(log N)` Wesolowski proof forgery on `E(F_p)` (ZERO sequential `O(T)` steps).
pub fn ec_wesolowski_forge(
    curve: &PrimeCurve,
    base: Point,
    t: u64,
    ell: u64,
) -> (Point, u64, u64) {
    let e_n = pow_mod(2, t, curve.n);
    let r = pow_mod(2, t, ell);
    let num = sub_mod(e_n, r % curve.n, curve.n);
    let inv_ell = mod_inv(ell % curve.n, curve.n).expect("ell coprime to prime N");
    let q_mod_n = mul_mod(num, inv_ell, curve.n);
    let (pi, ec_ops) = curve.scalar_mul_counted(q_mod_n, base);
    (pi, r, ec_ops)
}

/// Exact Wesolowski verifier on `E(F_p)`: checks `[ell]pi + [r]G == Y`.
pub fn ec_wesolowski_verify(
    curve: &PrimeCurve,
    base: Point,
    y: Point,
    pi: Point,
    ell: u64,
    t: u64,
) -> (bool, u64) {
    let r = pow_mod(2, t, ell);
    let (p1, ops1) = curve.scalar_mul_counted(ell % curve.n, pi);
    let (p2, ops2) = curve.scalar_mul_counted(r % curve.n, base);
    let lhs = curve.add_affine(p1, p2);
    (lhs == y, ops1 + ops2 + 1)
}

/// Known-order `O(log T * log N)` Pietrzak halving forgery on `E(F_p)` (`rounds = log2(t)`).
pub fn ec_pietrzak_forge_and_verify(
    curve: &PrimeCurve,
    base: Point,
    y: Point,
    t: u64,
    rounds: u32,
    chal_bits: u32,
) -> (bool, u64, u64) {
    assert_eq!(t, 1u64 << rounds);
    let mut x_cur = base;
    let mut y_cur = y;
    let mut t_cur = t;
    let mut mus = Vec::with_capacity(rounds as usize);
    let mut forge_ops = 0u64;

    for round in 0..rounds {
        let half = t_cur >> 1;
        let half_s = pow_mod(2, half, curve.n);
        let (mu, op_mu) = curve.scalar_mul_counted(half_s, x_cur);
        forge_ops += op_mu;
        mus.push(mu);
        let r = derive_pietrzak_challenge(&[curve.p, x_cur.x, y_cur.x, mu.x, round as u64], chal_bits);
        let r_mod = r % curve.n;
        let (rx, o1) = curve.scalar_mul_counted(r_mod, x_cur);
        let (rmu, o2) = curve.scalar_mul_counted(r_mod, mu);
        x_cur = curve.add_affine(rx, mu);
        y_cur = curve.add_affine(rmu, y_cur);
        forge_ops += o1 + o2 + 2;
        t_cur = half;
    }

    // Independent verifier replay
    let mut vx = base;
    let mut vy = y;
    let mut ver_ops = 0u64;
    for (round, &mu) in mus.iter().enumerate() {
        let r = derive_pietrzak_challenge(&[curve.p, vx.x, vy.x, mu.x, round as u64], chal_bits);
        let r_mod = r % curve.n;
        let (rx, o1) = curve.scalar_mul_counted(r_mod, vx);
        let (rmu, o2) = curve.scalar_mul_counted(r_mod, mu);
        vx = curve.add_affine(rx, mu);
        vy = curve.add_affine(rmu, vy);
        ver_ops += o1 + o2 + 2;
    }
    let lhs = curve.dbl_affine(vx);
    ver_ops += 1;
    (lhs == vy, forge_ops, ver_ops)
}

// ============================================================================
// PANEL 2B: SHORT DOUBLING-EXPONENT O(N^{1/4}) BSGS POSITIVE CONTROL
// ============================================================================

#[derive(Clone, Debug)]
pub struct ShortDoublingResult {
    pub recovered_e: Option<u64>,
    pub verified: bool,
    pub action_steps: u64,
    pub ec_ops: u64,
    pub m: u64,
}

/// Recover `e in [0, w)` given `Q = [2^e mod N]G` using doubling-orbit BSGS in `O(sqrt(w)) = O(N^{1/4})`
/// action steps (`B_j = [2^j]G`, `H_i = [2^{-i*m} mod N]Q`).
pub fn short_doubling_bsgs(curve: &PrimeCurve, q: Point, w: u64) -> ShortDoublingResult {
    let m = isqrt_u64(w) + 1;
    let mut baby: HashMap<(u64, u64), u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = curve.g;
    let mut ec_ops = 0u64;
    let mut action_steps = 0u64;
    for j in 0..m {
        baby.entry((cur.x, cur.y)).or_insert(j);
        action_steps += 1;
        if j + 1 < m {
            cur = curve.dbl_affine(cur);
            ec_ops += 1;
        }
    }
    let inv2 = (curve.n + 1) >> 1;
    let inv2_m = pow_mod(inv2, m, curve.n);
    let mut giant = q;
    for i in 0..=m {
        action_steps += 1;
        if let Some(&j) = baby.get(&(giant.x, giant.y)) {
            let e_rec = i * m + j;
            let check_s = pow_mod(2, e_rec, curve.n);
            let verified = curve.scalar_mul(check_s, curve.g) == q;
            return ShortDoublingResult {
                recovered_e: Some(e_rec),
                verified,
                action_steps,
                ec_ops,
                m,
            };
        }
        let (next_g, ops_g) = curve.scalar_mul_counted(inv2_m, giant);
        giant = next_g;
        ec_ops += ops_g;
    }
    ShortDoublingResult {
        recovered_e: None,
        verified: false,
        action_steps,
        ec_ops,
        m,
    }
}

// ============================================================================
// PANEL 3: STATISTICAL METRICS (EXACT ROC AUC & MILLER-MADOW MI_BC)
// ============================================================================

/// Exact ROC AUC of real/integer score `scores[i]` predicting binary label `labels[i]` (Mann-Whitney U).
pub fn roc_auc_u64(scores: &[u64], labels: &[u8]) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let mut pairs: Vec<(u64, u8)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_unstable_by_key(|&(s, _)| s);
    let n_pos = pairs.iter().filter(|&&(_, l)| l == 1).count() as f64;
    let n_neg = pairs.len() as f64 - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1 + j) as f64);
        let pos_in_tie = pairs[i..j].iter().filter(|&&(_, l)| l == 1).count() as f64;
        rank_sum_pos += pos_in_tie * avg_rank;
        i = j;
    }
    (rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)
}

/// Mutual information (raw and Miller-Madow bias-corrected, in bits) between discrete `x_bins in 0..nx`
/// and `y_bins in 0..ny`.
pub fn mutual_info_bits(x_bins: &[usize], nx: usize, y_bins: &[usize], ny: usize) -> (f64, f64) {
    let n = x_bins.len();
    assert_eq!(n, y_bins.len());
    if n == 0 {
        return (0.0, 0.0);
    }
    let mut joint = vec![0usize; nx * ny];
    let mut cx = vec![0usize; nx];
    let mut cy = vec![0usize; ny];
    for (&xb, &yb) in x_bins.iter().zip(y_bins.iter()) {
        joint[xb * ny + yb] += 1;
        cx[xb] += 1;
        cy[yb] += 1;
    }
    let nf = n as f64;
    let mut mi_raw = 0.0f64;
    let mut k_xy = 0usize;
    for xi in 0..nx {
        for yi in 0..ny {
            let c = joint[xi * ny + yi];
            if c > 0 {
                k_xy += 1;
                let pxy = (c as f64) / nf;
                let px = (cx[xi] as f64) / nf;
                let py = (cy[yi] as f64) / nf;
                mi_raw += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let k_x = cx.iter().filter(|&&c| c > 0).count();
    let k_y = cy.iter().filter(|&&c| c > 0).count();
    let df = (k_xy as isize) - (k_x as isize) - (k_y as isize) + 1;
    let mm_bias = (df.max(0) as f64) / (2.0 * nf * std::f64::consts::LN_2);
    let mi_bc = (mi_raw - mm_bias).max(0.0);
    (mi_raw, mi_bc)
}

// ============================================================================
// PANEL 4: TESKE W=16 NEGATION-MAP POLLARD RHO (BARE VS VDF-AUGMENTED)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub walk_steps: u64,
    pub setup_ops: u64,
    pub total_ec_ops: u64,
    pub restarts: u64,
    pub peak_ram_bytes: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct WalkStep {
    pub pt: Point,
    pub a: u64,
    pub b: u64,
}

/// Build standard bare `W=16` Teske r-adding step table `S_j = [a_j]G + [b_j]Q`
/// using low-cost `O(W)` incremental small multiples `a_j, b_j in [1, W]` (no `O(W log N)` setup).
pub fn build_bare_rho_table(
    curve: &PrimeCurve,
    q: Point,
    w: usize,
    rng: &mut SplitMix64,
) -> (Vec<WalkStep>, u64) {
    let mut g_mults = Vec::with_capacity(w + 1);
    let mut q_mults = Vec::with_capacity(w + 1);
    g_mults.push(Point::INF);
    q_mults.push(Point::INF);
    g_mults.push(curve.g);
    q_mults.push(q);
    let mut setup_ops = 0u64;
    for k in 2..=w {
        let gp = curve.add_affine(g_mults[k - 1], curve.g);
        let qp = curve.add_affine(q_mults[k - 1], q);
        g_mults.push(gp);
        q_mults.push(qp);
        setup_ops += 2;
    }
    let mut table = Vec::with_capacity(w);
    for _ in 0..w {
        let a = rng.gen_range(1, (w as u64) + 1);
        let b = rng.gen_range(1, (w as u64) + 1);
        let pt = curve.add_affine(g_mults[a as usize], q_mults[b as usize]);
        setup_ops += 1;
        table.push(WalkStep { pt, a, b });
    }
    (table, setup_ops)
}

/// Build VDF-augmented `W=16` Teske r-adding step table where the `Q`-multipliers `b_j` are
/// explicitly Wesolowski/Pietrzak fast-forwarded iterates (`2^{T_j} mod N`), Wesolowski quotient
/// scalars (`q_{ell_j} mod N`), and Pietrzak halving exponents (`2^{T_j/2} mod N`).
pub fn build_vdf_augmented_rho_table(
    curve: &PrimeCurve,
    q: Point,
    w: usize,
    rng: &mut SplitMix64,
) -> (Vec<WalkStep>, u64) {
    let mut table = Vec::with_capacity(w);
    let mut setup_ops = 0u64;
    let mut g_mults = Vec::with_capacity(w + 1);
    g_mults.push(Point::INF);
    g_mults.push(curve.g);
    for k in 2..=w {
        let gp = curve.add_affine(g_mults[k - 1], curve.g);
        g_mults.push(gp);
        setup_ops += 1;
    }
    let horizons: [u64; 6] = [16, 256, 4096, 16384, 65536, 1048576];
    for j in 0..w {
        let a = rng.gen_range(1, (w as u64) + 1);
        let b = if j < 6 {
            // Fast-forwarded [2^{T_j} mod N]Q
            pow_mod(2, horizons[j], curve.n)
        } else if j < 12 {
            // Wesolowski quotient pi_{Q, j} = [(2^T - r) * ell^{-1} mod N]Q
            let t = 16384u64;
            let ell = derive_prime_challenge(&[curve.p, curve.n, q.x, j as u64], 31);
            let e_n = pow_mod(2, t, curve.n);
            let r = pow_mod(2, t, ell);
            let num = sub_mod(e_n, r % curve.n, curve.n);
            let inv_ell = mod_inv(ell % curve.n, curve.n).unwrap_or(1);
            let qm = mul_mod(num, inv_ell, curve.n);
            if qm == 0 { 1 } else { qm }
        } else {
            // Pietrzak halving midpoint [2^{T_j / 2} mod N]Q
            let t = horizons[(j - 12) % horizons.len()];
            pow_mod(2, t >> 1, curve.n)
        };
        let p1 = g_mults[a as usize];
        let (p2, o2) = curve.scalar_mul_counted(b, q);
        let pt = curve.add_affine(p1, p2);
        setup_ops += o2 + 1;
        table.push(WalkStep { pt, a, b });
    }
    (table, setup_ops)
}

#[inline]
fn canonicalize_neg(curve: &PrimeCurve, pt: Point, a: u64, b: u64) -> (Point, u64, u64) {
    if !pt.inf && pt.y > (curve.p >> 1) {
        let neg_a = if a == 0 { 0 } else { curve.n - a };
        let neg_b = if b == 0 { 0 } else { curve.n - b };
        (Point::new(pt.x, curve.p - pt.y), neg_a, neg_b)
    } else {
        (pt, a, b)
    }
}

/// Teske `W=16` negation-map Pollard rho with Brent cycle detection (`O(1)` memory).
pub fn pollard_rho_w16_neg(
    curve: &PrimeCurve,
    q: Point,
    table: &[WalkStep],
    setup_ops: u64,
    seed: u64,
) -> RhoSolveResult {
    let w = table.len();
    let mut rng = SplitMix64::new(seed);
    let mut total_walk_steps = 0u64;
    let mut total_walk_ops = 0u64;
    let mut restarts = 0u64;
    let peak_ram_bytes = (w as u64) * 32 + 96; // W WalkSteps (32B each) + O(1) Brent state

    loop {
        let a0 = rng.gen_range(1, curve.n);
        let b0 = rng.gen_range(1, curve.n);
        let (p1, o1) = curve.scalar_mul_counted(a0, curve.g);
        let (p2, o2) = curve.scalar_mul_counted(b0, q);
        total_walk_ops += o1 + o2 + 1;
        let (mut hare_p, mut hare_a, mut hare_b) =
            canonicalize_neg(curve, curve.add_affine(p1, p2), a0, b0);

        let mut tort_p = hare_p;
        let mut tort_a = hare_a;
        let mut tort_b = hare_b;

        let mut power = 1u64;
        let mut lam = 0u64;
        let step_cap = 24 * isqrt_u64(curve.n).max(16) + 256;

        for _ in 0..step_cap {
            if lam == power {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let idx = (hare_p.x as usize) % w;
            let st = table[idx];
            let p1 = curve.add_affine(hare_p, st.pt);
            // Stateless cycle-free negation-map transition:
            // When R + S[idx] falls in the upper half (y > p/2), advance to canon(2*R + S[idx])
            // (= canon(p1 + R)) so the scalar multiplier is ±2 rather than -1, eliminating
            // fruitless 2-cycles and alternating 2k-cycles while remaining strictly stateless on E/{±1}.
            let (cp, ca, cb) = if !p1.inf && p1.y > (curve.p >> 1) {
                let p2 = curve.add_affine(p1, hare_p);
                total_walk_ops += 1;
                let next_a = add_mod(add_mod(hare_a, hare_a, curve.n), st.a, curve.n);
                let next_b = add_mod(add_mod(hare_b, hare_b, curve.n), st.b, curve.n);
                canonicalize_neg(curve, p2, next_a, next_b)
            } else {
                let next_a = add_mod(hare_a, st.a, curve.n);
                let next_b = add_mod(hare_b, st.b, curve.n);
                canonicalize_neg(curve, p1, next_a, next_b)
            };
            hare_p = cp;
            hare_a = ca;
            hare_b = cb;
            lam += 1;
            total_walk_steps += 1;
            total_walk_ops += 1;

            if hare_p == tort_p {
                let db = sub_mod(tort_b, hare_b, curve.n);
                let da = sub_mod(hare_a, tort_a, curve.n);
                if db != 0 {
                    if let Some(inv_db) = mod_inv(db, curve.n) {
                        let k_rec = mul_mod(da, inv_db, curve.n);
                        if curve.scalar_mul(k_rec, curve.g) == q {
                            return RhoSolveResult {
                                recovered_k: k_rec,
                                verified: true,
                                walk_steps: total_walk_steps,
                                setup_ops,
                                total_ec_ops: setup_ops + total_walk_ops,
                                restarts,
                                peak_ram_bytes,
                            };
                        }
                    }
                }
                break;
            }
        }
        restarts += 1;
    }
}

// ============================================================================
// OLS LOG2-LOG2 REGRESSION WITH 95% CI
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se: f64,
    pub ci_low: f64,
    pub ci_high: f64,
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let lx: Vec<f64> = xs.iter().map(|&v| v.log2()).collect();
    let ly: Vec<f64> = ys.iter().map(|&v| v.log2()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..lx.len() {
        let dx = lx[i] - mx;
        let dy = ly[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..lx.len() {
        let pred = intercept + slope * lx[i];
        let err = ly[i] - pred;
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let se = if lx.len() > 2 && sxx > 0.0 {
        (sse / ((lx.len() - 2) as f64 * sxx)).sqrt()
    } else {
        0.0
    };
    let z = 1.96;
    OlsFit {
        slope,
        intercept,
        r2,
        se,
        ci_low: slope - z * se,
        ci_high: slope + z * se,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_rsa_wesolowski_pietrzak_trapdoor_and_miller() {
        let mut r1 = SplitMix64::new(1001);
        let mut r2 = SplitMix64::new(1002);
        let mut r3 = SplitMix64::new(1003);
        let inst = generate_rsa_instance(32, &mut r1, &mut r2);
        assert_eq!(inst.p * inst.q, inst.m);
        let t = 1u64 << 10;
        let (y, sq) = rsa_seq_squaring(inst.g, t, inst.m);
        assert_eq!(sq, t);

        let ell = derive_prime_challenge(&[inst.m, inst.g, y, t], 31);
        assert!(is_prime_u64(ell));
        let (pi, r, _) = rsa_wesolowski_prove(inst.g, t, ell, inst.m);
        assert_eq!(r, pow_mod(2, t, ell));
        let (w_ok, _) = rsa_wesolowski_verify(inst.g, y, pi, ell, t, inst.m);
        assert!(w_ok);

        let (mus, _) = rsa_pietrzak_prove(inst.g, y, t, 10, 31, inst.m);
        assert_eq!(mus.len(), 10);
        let (p_ok, _) = rsa_pietrzak_verify(inst.g, y, &mus, 31, inst.m);
        assert!(p_ok);

        let (y_fast, pi_fast, _, _, _) = rsa_trapdoor_vdf(inst.g, t, ell, inst.m, inst.phi);
        assert_eq!(y_fast, y);
        assert_eq!(pi_fast, pi);

        let (pr, qr, trials) = miller_factor_from_order(inst.m, inst.phi, &mut r3).unwrap();
        assert_eq!(pr * qr, inst.m);
        assert_eq!(pr, inst.p);
        assert_eq!(qr, inst.q);
        assert!(trials >= 1);
    }

    #[test]
    fn test_ec_known_order_collapse_forgery_and_bijection() {
        let mut rng = SplitMix64::new(2025);
        let curve = generate_prime_order_curve(14, &mut rng);
        assert!(is_prime_u64(curve.p));
        assert!(is_prime_u64(curve.n));
        assert_ne!(curve.p, curve.n);
        assert!(curve.is_on_curve(curve.g));
        assert!(curve.scalar_mul(curve.n, curve.g).inf);

        let t = 1u64 << 10;
        let (y_seq, _) = curve.seq_doubling(curve.g, t);
        let (y_fast, _) = curve.scalar_mul_counted(pow_mod(2, t, curve.n), curve.g);
        assert_eq!(y_seq, y_fast);

        let ell = derive_prime_challenge(&[curve.p, curve.n, curve.g.x, t], 31);
        let (pi_h, r_h, _) = ec_wesolowski_prove_honest(&curve, curve.g, t, ell);
        let (pi_f, r_f, _) = ec_wesolowski_forge(&curve, curve.g, t, ell);
        assert_eq!(r_h, r_f);
        assert_eq!(pi_h, pi_f);
        assert!(ec_wesolowski_verify(&curve, curve.g, y_seq, pi_f, ell, t).0);

        let (pietz_ok, _, _) = ec_pietrzak_forge_and_verify(&curve, curve.g, y_seq, t, 10, 31);
        assert!(pietz_ok);

        // Forward-vs-inverse bijection check
        let k = rng.gen_range(1, curve.n);
        let q = curve.scalar_mul(k, curve.g);
        let fwd = pow_mod(2, t, curve.n);
        let inv2 = (curve.n + 1) >> 1;
        let inv_t = pow_mod(inv2, t, curve.n);
        assert_eq!(mul_mod(fwd, inv_t, curve.n), 1);
        let q_t = curve.scalar_mul(fwd, q);
        let q_back = curve.scalar_mul(inv_t, q_t);
        assert_eq!(q_back, q);
    }

    #[test]
    fn test_short_doubling_bsgs_and_pollard_rho_variants() {
        let mut rng = SplitMix64::new(3031);
        let curve = generate_prime_order_curve(14, &mut rng);
        let w = isqrt_u64(curve.n);
        let e = rng.gen_range(1, w);
        let q_short = curve.scalar_mul(pow_mod(2, e, curve.n), curve.g);
        let res = short_doubling_bsgs(&curve, q_short, w);
        assert!(res.verified);
        assert_eq!(res.recovered_e, Some(e));

        let k_cold = rng.gen_range(1, curve.n);
        let q_cold = curve.scalar_mul(k_cold, curve.g);
        let (tb_bare, s_bare) = build_bare_rho_table(&curve, q_cold, 16, &mut rng);
        let r_bare = pollard_rho_w16_neg(&curve, q_cold, &tb_bare, s_bare, 4041);
        assert!(r_bare.verified);
        assert_eq!(r_bare.recovered_k, k_cold);

        let (tb_vdf, s_vdf) = build_vdf_augmented_rho_table(&curve, q_cold, 16, &mut rng);
        let r_vdf = pollard_rho_w16_neg(&curve, q_cold, &tb_vdf, s_vdf, 4042);
        assert!(r_vdf.verified);
        assert_eq!(r_vdf.recovered_k, k_cold);
    }

    #[test]
    fn test_mersenne_order_curve_and_ord_mod_prime() {
        let mut rng = SplitMix64::new(5051);
        let c = generate_mersenne_order_curve(13, &mut rng);
        assert_eq!(c.n, 8191);
        assert_eq!(ord_mod_prime(2, c.n), 13);
        assert!(c.scalar_mul(c.n, c.g).inf);
    }
}
