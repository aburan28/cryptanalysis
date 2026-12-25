#![forbid(unsafe_code)]

pub mod internal_f4_ecdlp;
pub mod msolve_f4;
pub mod poly_semaev;
pub mod weil_fp3;

/// Deterministic SplitMix64 PRNG matching `SEEDS.json`.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn from_domain(master: u64, domain: u64, salt: u64) -> Self {
        let mut s = Self::new(master ^ domain.rotate_left(17));
        let _ = s.next_u64();
        s.state = s.state.wrapping_add(salt.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let _ = s.next_u64();
        s
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        self.next_u64() % bound
    }

    pub fn next_nonzero_fp(&mut self, p: u64) -> u64 {
        1 + self.next_range(p - 1)
    }
}

/// Shared prime-field operation counter across all Panel 3 cold blind ECDLP arms.
#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub mul: u64,
    pub sqr: u64,
    pub inv: u64,
    pub add: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.mul + self.sqr + 30 * self.inv
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { p - (b - a) }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn fp_sqr(a: u64, p: u64) -> u64 {
    ((a as u128 * a as u128) % (p as u128)) as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul(acc, base, p);
        }
        base = fp_sqr(base, p);
        exp >>= 1;
    }
    acc
}

pub fn fp_inv(a: u64, p: u64) -> u64 {
    assert!(!a.is_multiple_of(p), "division by zero in F_p");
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
    debug_assert_eq!(r, 1);
    if t < 0 {
        (t + p as i128) as u64
    } else {
        t as u64
    }
}

#[inline]
pub fn fp_mul_c(a: u64, b: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.mul += 1;
    fp_mul(a, b, p)
}

#[inline]
pub fn fp_sqr_c(a: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.sqr += 1;
    fp_sqr(a, p)
}

#[inline]
pub fn fp_inv_c(a: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.inv += 1;
    fp_inv(a, p)
}

/// Tonelli-Shanks / Legendre square root mod odd prime `p`, returning smaller of `(y, p - y)`.
pub fn fp_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if fp_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = fp_pow(n, (p + 1) / 4, p);
        return Some(r.min(p - r));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while fp_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(n, q, p);
    let mut r = fp_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = fp_sqr(t, p);
        while t2 != 1 {
            t2 = fp_sqr(t2, p);
            i += 1;
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = fp_sqr(b, p);
        }
        m = i;
        c = fp_sqr(b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
    Some(r.min(p - r))
}

pub type AffinePoint = Option<(u64, u64)>;

/// Ordinary prime-order short-Weierstrass curve `y^2 = x^3 + a*x + b` over `F_p`.
#[derive(Clone, Copy, Debug)]
pub struct PrimeCurve {
    pub p: u64,
    pub bits: u32,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub j: u64,
    pub g: (u64, u64),
}

impl PrimeCurve {
    pub fn rhs(&self, x: u64) -> u64 {
        let p = self.p;
        let x2 = fp_sqr(x, p);
        let x3 = fp_mul(x2, x, p);
        let ax = fp_mul(self.a, x, p);
        fp_add(fp_add(x3, ax, p), self.b, p)
    }

    pub fn on_curve(&self, pt: AffinePoint) -> bool {
        match pt {
            None => true,
            Some((x, y)) => x < self.p && y < self.p && fp_sqr(y, self.p) == self.rhs(x),
        }
    }

    pub fn lift_x(&self, x: u64) -> AffinePoint {
        let y = fp_sqrt(self.rhs(x % self.p), self.p)?;
        Some((x % self.p, y))
    }

    pub fn neg(&self, pt: AffinePoint) -> AffinePoint {
        pt.map(|(x, y)| (x, fp_neg(y, self.p)))
    }

    pub fn add(&self, p1: AffinePoint, p2: AffinePoint) -> AffinePoint {
        let (Some((x1, y1)), Some((x2, y2))) = (p1, p2) else {
            return p1.or(p2);
        };
        let p = self.p;
        let lam = if x1 == x2 {
            if fp_add(y1, y2, p) == 0 {
                return None;
            }
            let num = fp_add(fp_mul(3, fp_sqr(x1, p), p), self.a, p);
            let den = fp_inv(fp_add(y1, y1, p), p);
            fp_mul(num, den, p)
        } else {
            let num = fp_sub(y2, y1, p);
            let den = fp_inv(fp_sub(x2, x1, p), p);
            fp_mul(num, den, p)
        };
        let x3 = fp_sub(fp_sub(fp_sqr(lam, p), x1, p), x2, p);
        let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
        Some((x3, y3))
    }

    pub fn add_counted(&self, p1: AffinePoint, p2: AffinePoint, c: &mut OpCounter) -> AffinePoint {
        let (Some((x1, y1)), Some((x2, y2))) = (p1, p2) else {
            return p1.or(p2);
        };
        let p = self.p;
        let lam = if x1 == x2 {
            c.add += 1;
            if fp_add(y1, y2, p) == 0 {
                return None;
            }
            let x1_sq = fp_sqr_c(x1, p, c);
            let three_x1_sq = fp_add(fp_add(x1_sq, x1_sq, p), x1_sq, p);
            let num = fp_add(three_x1_sq, self.a, p);
            c.add += 3;
            let den = fp_inv_c(fp_add(y1, y1, p), p, c);
            fp_mul_c(num, den, p, c)
        } else {
            c.add += 2;
            let num = fp_sub(y2, y1, p);
            let den = fp_inv_c(fp_sub(x2, x1, p), p, c);
            fp_mul_c(num, den, p, c)
        };
        let lam2 = fp_sqr_c(lam, p, c);
        let x3 = fp_sub(fp_sub(lam2, x1, p), x2, p);
        let y3 = fp_sub(fp_mul_c(lam, fp_sub(x1, x3, p), p, c), y1, p);
        c.add += 4;
        Some((x3, y3))
    }

    pub fn scalar_mul(&self, mut k: u64, pt: AffinePoint) -> AffinePoint {
        let mut acc = None;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn scalar_mul_counted(&self, mut k: u64, pt: AffinePoint, c: &mut OpCounter) -> AffinePoint {
        let mut acc = None;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_counted(acc, base, c);
            }
            base = self.add_counted(base, base, c);
            k >>= 1;
        }
        acc
    }
}

/// Canonical signed factor-base relation: sorted `(x_coord, sign)` pairs with `sign in {-1, +1}`.
pub type CanonicalRelation = Vec<(u64, i8)>;

// ---- Univariate F_p[x] helpers (low-degree first: coeffs[i] * x^i) ----

pub fn uni_trim(mut v: Vec<u64>, p: u64) -> Vec<u64> {
    for c in &mut v {
        *c %= p;
    }
    while v.last().copied() == Some(0) {
        v.pop();
    }
    v
}

pub fn uni_eval(coeffs: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in coeffs.iter().rev() {
        acc = fp_add(fp_mul(acc, x, p), c % p, p);
    }
    acc
}

pub fn uni_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0) % p;
        let bv = b.get(i).copied().unwrap_or(0) % p;
        *slot = fp_sub(av, bv, p);
    }
    uni_trim(out, p)
}

pub fn uni_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ca) in a.iter().enumerate() {
        if ca % p == 0 {
            continue;
        }
        for (j, &cb) in b.iter().enumerate() {
            if cb % p != 0 {
                out[i + j] = fp_add(out[i + j], fp_mul(ca % p, cb % p, p), p);
            }
        }
    }
    uni_trim(out, p)
}

pub fn uni_divmod(num: &[u64], den: &[u64], p: u64) -> (Vec<u64>, Vec<u64>) {
    let mut r = uni_trim(num.to_vec(), p);
    let d = uni_trim(den.to_vec(), p);
    assert!(!d.is_empty(), "polynomial division by zero");
    if r.len() < d.len() {
        return (Vec::new(), r);
    }
    let deg_d = d.len() - 1;
    let inv_lc = fp_inv(d[deg_d], p);
    let mut q = vec![0u64; r.len() - d.len() + 1];
    while r.len() >= d.len() && !r.is_empty() {
        let shift = r.len() - d.len();
        let coeff = fp_mul(*r.last().unwrap(), inv_lc, p);
        q[shift] = coeff;
        for (i, &dc) in d.iter().enumerate() {
            let sub = fp_mul(coeff, dc, p);
            r[shift + i] = fp_sub(r[shift + i], sub, p);
        }
        while r.last().copied() == Some(0) {
            r.pop();
        }
    }
    (uni_trim(q, p), r)
}

pub fn uni_mod(num: &[u64], den: &[u64], p: u64) -> Vec<u64> {
    uni_divmod(num, den, p).1
}

pub fn uni_make_monic(poly: &[u64], p: u64) -> Vec<u64> {
    let mut v = uni_trim(poly.to_vec(), p);
    if let Some(&lc) = v.last() {
        let inv = fp_inv(lc, p);
        for c in &mut v {
            *c = fp_mul(*c, inv, p);
        }
    }
    v
}

pub fn uni_gcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r0 = uni_trim(a.to_vec(), p);
    let mut r1 = uni_trim(b.to_vec(), p);
    while !r1.is_empty() {
        let rem = uni_mod(&r0, &r1, p);
        r0 = r1;
        r1 = rem;
    }
    uni_make_monic(&r0, p)
}

pub fn uni_powmod(base: &[u64], mut exp: u64, modulus: &[u64], p: u64) -> Vec<u64> {
    let m = uni_trim(modulus.to_vec(), p);
    assert!(!m.is_empty());
    if m.len() == 1 {
        return Vec::new();
    }
    let mut acc = vec![1u64];
    let mut b = uni_mod(base, &m, p);
    while exp > 0 {
        if exp & 1 == 1 {
            acc = uni_mod(&uni_mul(&acc, &b, p), &m, p);
        }
        b = uni_mod(&uni_mul(&b, &b, p), &m, p);
        exp >>= 1;
    }
    acc
}

/// Exact `F_p`-rational roots of a univariate polynomial `f(z) in F_p[z]`
/// via Frobenius `gcd(f(z), z^p - z)` followed by Cantor-Zassenhaus equal-degree splitting.
pub fn uni_roots_in_fp(coeffs: &[u64], p: u64) -> Vec<u64> {
    let f = uni_make_monic(coeffs, p);
    if f.len() <= 1 {
        return Vec::new();
    }
    let zp = uni_powmod(&[0, 1], p, &f, p);
    let zp_minus_z = uni_sub(&zp, &[0, 1], p);
    let g = uni_gcd(&f, &zp_minus_z, p);
    let mut roots = Vec::new();
    let mut rng = SplitMix64::new(0x517C_C1B7_2722_0A95 ^ p);
    split_linear_factors(&g, p, &mut rng, &mut roots);
    roots.sort_unstable();
    roots.dedup();
    for &r in &roots {
        assert_eq!(uni_eval(&f, r, p), 0, "root verification failed");
    }
    roots
}

fn split_linear_factors(g: &[u64], p: u64, rng: &mut SplitMix64, out: &mut Vec<u64>) {
    let g = uni_make_monic(g, p);
    if g.len() <= 1 {
        return;
    }
    if g.len() == 2 {
        // g(z) = g[0] + z = 0 => z = -g[0] mod p
        out.push(fp_neg(g[0], p));
        return;
    }
    if g.len() == 3 {
        // Quadratic z^2 + b z + c = 0
        let b = g[1];
        let c = g[0];
        let disc = fp_sub(fp_sqr(b, p), fp_mul(4, c, p), p);
        let s = fp_sqrt(disc, p).expect("split factor must have F_p roots");
        let inv2 = fp_inv(2, p);
        out.push(fp_mul(fp_sub(s, b, p), inv2, p));
        out.push(fp_mul(fp_sub(fp_neg(s, p), b, p), inv2, p));
        return;
    }
    loop {
        let shift = rng.next_range(p);
        let lin = vec![shift, 1u64];
        let h = uni_powmod(&lin, (p - 1) / 2, &g, p);
        let h_minus_1 = uni_sub(&h, &[1u64], p);
        let d = uni_gcd(&g, &h_minus_1, p);
        if d.len() > 1 && d.len() < g.len() {
            let (q, rem) = uni_divmod(&g, &d, p);
            debug_assert!(rem.is_empty());
            split_linear_factors(&d, p, rng, out);
            split_linear_factors(&q, p, rng, out);
            return;
        }
    }
}

pub fn frozen_prime_curves() -> [PrimeCurve; 4] {
    [
        PrimeCurve { p: 307, bits: 9, a: 1, b: 6, r: 331, j: 148, g: (2, 4) },
        PrimeCurve { p: 1009, bits: 10, a: 1, b: 14, r: 1013, j: 928, g: (1, 4) },
        PrimeCurve { p: 4099, bits: 13, a: 1, b: 34, r: 4049, j: 4053, g: (1, 6) },
        PrimeCurve { p: 16381, bits: 14, a: 1, b: 61, r: 16361, j: 1675, g: (1, 3303) },
    ]
}
