//! Strictly ordinary non-special prime-field elliptic curve safety gate and counted
//! affine Weierstrass arithmetic (`ecdlp-index-calculus-only` Rule 1).
//!
//! Rejects singular (`Delta == 0`), special-automorphism (`j == 0, 1728`),
//! `F_p`-isogenous to `j in {0, 1728}` (`4p - t^2 in square U 3*square`),
//! supersingular (`t == 0 mod p`), anomalous (`#E(F_p) == p`), composite-order,
//! low-embedding-degree MOV (`k < 25`), and oversized factor-base (`|B| >= 0.48 * sqrt(n)`)
//! instances before any Pure-IC execution.

use super::poly_arith::CountedFp;

/// Affine Weierstrass point `(x, y)` on `E(F_p)`. The point at infinity `O` is `None`.
pub type EcPoint = [u64; 2];

/// Certified strictly ordinary non-special prime-field curve `E/F_p : y^2 = x^3 + a*x + b`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OrdinaryCurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub trace: i64,
    pub discriminant_mod_p: u64,
    pub j_invariant: u64,
    pub frobenius_discriminant: i128,
    pub mov_min_checked_degree: usize,
}

#[inline]
pub fn mod_add_u64(a: u64, b: u64, m: u64) -> u64 {
    let (s, carry) = a.overflowing_add(b);
    if carry || s >= m {
        s.wrapping_sub(m)
    } else {
        s
    }
}

#[inline]
pub fn mod_sub_u64(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mod_mul_u64(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn mod_pow_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    base %= m;
    let mut out = 1u64;
    while exp > 0 {
        if exp & 1 == 1 {
            out = mod_mul_u64(out, base, m);
        }
        exp >>= 1;
        if exp > 0 {
            base = mod_mul_u64(base, base, m);
        }
    }
    out
}

pub fn mod_inv_u64(a: u64, p: u64) -> u64 {
    assert!(
        p > 2 && !a.is_multiple_of(p),
        "mod_inv_u64 requires nonzero residue mod prime p"
    );
    mod_pow_u64(a % p, p - 2, p)
}

/// Deterministic Miller-Rabin primality test exact for all 64-bit unsigned integers.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for small in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n.is_multiple_of(small) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    for witness in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if witness >= n {
            continue;
        }
        let mut x = mod_pow_u64(witness, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul_u64(x, x, n);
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

pub fn is_perfect_square_i128(n: i128) -> bool {
    if n < 0 {
        return false;
    }
    if n <= 1 {
        return true;
    }
    let u = n as u128;
    let mut x = 1u128 << ((128 - u.leading_zeros()).div_ceil(2));
    loop {
        let y = (x + u / x) >> 1;
        if y >= x {
            return x * x == u;
        }
        x = y;
    }
}

pub fn legendre_u64(a: u64, p: u64) -> i8 {
    let rem = a % p;
    if rem == 0 {
        return 0;
    }
    let r = mod_pow_u64(rem, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Deterministic Tonelli-Shanks square root modulo odd prime `p`, returning `min(r, p - r)`.
pub fn sqrt_mod_u64(a: u64, p: u64) -> Option<u64> {
    let rem = a % p;
    if rem == 0 {
        return Some(0);
    }
    if legendre_u64(rem, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = mod_pow_u64(rem, (p + 1) / 4, p);
        return Some(r.min(p - r));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_u64(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow_u64(z, q, p);
    let mut t = mod_pow_u64(rem, q, p);
    let mut r = mod_pow_u64(rem, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mod_mul_u64(t, t, p);
        while tmp != 1 {
            tmp = mod_mul_u64(tmp, tmp, p);
            i += 1;
            if i >= m {
                return None;
            }
        }
        let b = mod_pow_u64(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul_u64(b, b, p);
        t = mod_mul_u64(t, c, p);
        r = mod_mul_u64(r, b, p);
    }
    Some(r.min(p - r))
}

/// Exact Legendre-sum curve point count `#E(F_p)` for small/moderate primes.
pub fn count_curve_points_legendre(p: u64, a: u64, b: u64) -> u64 {
    let a = a % p;
    let b = b % p;
    let mut pts = 1u64;
    for x in 0..p {
        let x2 = mod_mul_u64(x, x, p);
        let x3 = mod_mul_u64(x2, x, p);
        let ax = mod_mul_u64(a, x, p);
        let rhs = mod_add_u64(mod_add_u64(x3, ax, p), b, p);
        match legendre_u64(rhs, p) {
            0 => pts += 1,
            1 => pts += 2,
            _ => {}
        }
    }
    pts
}

/// Mandatory programmatic safety gate enforcing `ecdlp-index-calculus-only` Rule 1 & Rule 3(1).
pub fn assert_ordinary_nonspecial_curve(
    p: u64,
    a: u64,
    b: u64,
    order: Option<u64>,
    b_size: Option<usize>,
) -> Result<OrdinaryCurveFp, String> {
    if p <= 3 || !is_prime_u64(p) {
        return Err(format!("field modulus p = {p} must be a prime > 3"));
    }
    let a_mod = a % p;
    let b_mod = b % p;

    // 4*a^3 + 27*b^2 mod p
    let a3 = mod_mul_u64(mod_mul_u64(a_mod, a_mod, p), a_mod, p);
    let b2 = mod_mul_u64(b_mod, b_mod, p);
    let four_a3 = mod_mul_u64(4 % p, a3, p);
    let twentyseven_b2 = mod_mul_u64(27 % p, b2, p);
    let j_den = mod_add_u64(four_a3, twentyseven_b2, p);
    let neg_16 = p - (16 % p);
    let disc = mod_mul_u64(neg_16 % p, j_den, p);
    if j_den == 0 || disc == 0 {
        return Err(format!(
            "singular curve rejected: Delta(E) == 0 mod {p} for (a, b) = ({a_mod}, {b_mod})"
        ));
    }

    let j_num = mod_mul_u64(1728 % p, four_a3, p);
    let j_inv = mod_mul_u64(j_num, mod_inv_u64(j_den, p), p);
    if j_inv == 0 {
        return Err(format!(
            "excluded special curve rejected: j(E) == 0 mod {p} (order-6 CM / GLV family)"
        ));
    }
    if j_inv == 1728 % p {
        return Err(format!(
            "excluded special curve rejected: j(E) == 1728 mod {p} (order-4 CM family)"
        ));
    }

    let n = match order {
        Some(ord) => {
            if p <= 20_000 {
                let exact = count_curve_points_legendre(p, a_mod, b_mod);
                if exact != ord {
                    return Err(format!(
                        "supplied curve order {ord} mismatches exact #E(F_{p}) = {exact}"
                    ));
                }
            }
            ord
        }
        None => {
            if p > 2_000_000 {
                return Err(format!(
                    "explicit curve order required for large prime p = {p} > 2_000_000"
                ));
            }
            count_curve_points_legendre(p, a_mod, b_mod)
        }
    };

    let trace_i128 = (p as i128) + 1 - (n as i128);
    if trace_i128.rem_euclid(p as i128) == 0 {
        return Err(format!(
            "excluded supersingular curve rejected: trace t = {trace_i128} == 0 mod {p}"
        ));
    }
    if n == p {
        return Err(format!(
            "excluded anomalous curve rejected: #E(F_{p}) == p == {p}"
        ));
    }
    let disc_frob = 4 * (p as i128) - trace_i128 * trace_i128;
    if disc_frob <= 0 {
        return Err(format!(
            "invalid Hasse bound: 4p - t^2 = {disc_frob} <= 0 for p = {p}, n = {n}"
        ));
    }
    if !is_prime_u64(n) || n <= 3 {
        return Err(format!(
            "expected prime curve order n > 3, got #E(F_{p}) = {n}"
        ));
    }

    // Reject curves F_p-isogenous to j = 1728 (Q(sqrt(t^2 - 4p)) = Q(i), i.e. 4p - t^2 = u^2)
    // and curves F_p-isogenous to j = 0 (Q(sqrt(t^2 - 4p)) = Q(sqrt(-3)), i.e. 4p - t^2 = 3*u^2).
    if is_perfect_square_i128(disc_frob) {
        return Err(format!(
            "excluded CM-(-4) curve F_p-isogenous to j = 1728: 4p - t^2 = {disc_frob} is a square"
        ));
    }
    if disc_frob % 3 == 0 && is_perfect_square_i128(disc_frob / 3) {
        return Err(format!(
            "excluded CM-(-3) curve F_p-isogenous to j = 0: 4p - t^2 = {disc_frob} in 3*square"
        ));
    }

    // Check MOV embedding degree >= 25 (unless group order n <= 25 on tiny negative-test primes,
    // which are themselves rejected if p^k == 1 mod n for k < 25!).
    let mov_cap = 25usize;
    let mut acc = 1u64;
    let p_mod_n = p % n;
    if p_mod_n == 0 {
        return Err(format!("invalid p mod n == 0 on p = {p}, n = {n}"));
    }
    for k in 1..mov_cap {
        acc = mod_mul_u64(acc, p_mod_n, n);
        if acc == 1 {
            return Err(format!(
                "excluded low MOV embedding degree k = {k} < 25 on E/F_{p} (n = {n})"
            ));
        }
    }

    if let Some(b_sz) = b_size {
        if b_sz < 4 {
            return Err(format!("RR-Pade factor base size B = {b_sz} must be >= 4"));
        }
        let max_b = 0.48 * (n as f64).sqrt();
        if (b_sz as f64) >= max_b {
            return Err(format!(
                "factor base |B| = {b_sz} violates Pure-IC o(n^(1/2)) bound (< 0.48*sqrt({n}) = {max_b:.2})"
            ));
        }
    }

    Ok(OrdinaryCurveFp {
        p,
        a: a_mod,
        b: b_mod,
        order: n,
        trace: trace_i128 as i64,
        discriminant_mod_p: disc,
        j_invariant: j_inv,
        frobenius_discriminant: disc_frob,
        mov_min_checked_degree: mov_cap,
    })
}

impl OrdinaryCurveFp {
    pub fn rhs(&self, x: u64) -> u64 {
        let x = x % self.p;
        let x2 = mod_mul_u64(x, x, self.p);
        let x3 = mod_mul_u64(x2, x, self.p);
        let ax = mod_mul_u64(self.a, x, self.p);
        mod_add_u64(mod_add_u64(x3, ax, self.p), self.b, self.p)
    }

    pub fn on_curve(&self, pt: Option<EcPoint>) -> bool {
        let Some([x, y]) = pt else {
            return true;
        };
        if x >= self.p || y >= self.p {
            return false;
        }
        mod_mul_u64(y, y, self.p) == self.rhs(x)
    }

    pub fn neg(&self, pt: Option<EcPoint>) -> Option<EcPoint> {
        pt.map(|[x, y]| [x, if y == 0 { 0 } else { self.p - y }])
    }

    pub fn add(&self, p1: Option<EcPoint>, p2: Option<EcPoint>) -> Option<EcPoint> {
        let (Some([x1, y1]), Some([x2, y2])) = (p1, p2) else {
            return p1.or(p2);
        };
        let p = self.p;
        let lam = if x1 == x2 {
            if mod_add_u64(y1, y2, p) == 0 {
                return None;
            }
            let three_x1_sq = mod_mul_u64(3 % p, mod_mul_u64(x1, x1, p), p);
            let num = mod_add_u64(three_x1_sq, self.a, p);
            let den = mod_add_u64(y1, y1, p);
            mod_mul_u64(num, mod_inv_u64(den, p), p)
        } else {
            let num = mod_sub_u64(y2, y1, p);
            let den = mod_sub_u64(x2, x1, p);
            mod_mul_u64(num, mod_inv_u64(den, p), p)
        };
        let x3 = mod_sub_u64(mod_sub_u64(mod_mul_u64(lam, lam, p), x1, p), x2, p);
        let y3 = mod_sub_u64(mod_mul_u64(lam, mod_sub_u64(x1, x3, p), p), y1, p);
        Some([x3, y3])
    }

    pub fn scalar_mul(&self, pt: Option<EcPoint>, scalar: u64) -> Option<EcPoint> {
        let mut k = scalar % self.order;
        let mut res = None;
        let mut cur = pt;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(res, cur);
            }
            k >>= 1;
            if k > 0 {
                cur = self.add(cur, cur);
            }
        }
        res
    }

    pub fn add_counted(
        &self,
        p1: Option<EcPoint>,
        p2: Option<EcPoint>,
        f: &mut CountedFp,
    ) -> Option<EcPoint> {
        let (Some([x1, y1]), Some([x2, y2])) = (p1, p2) else {
            return p1.or(p2);
        };
        let lam = if x1 == x2 {
            if f.add(y1, y2) == 0 {
                return None;
            }
            let x1_sq = f.mul(x1, x1);
            let three_x1_sq = f.mul(3 % self.p, x1_sq);
            let num = f.add(three_x1_sq, self.a);
            let den = f.add(y1, y1);
            let inv_den = f.inv(den);
            f.mul(num, inv_den)
        } else {
            let num = f.sub(y2, y1);
            let den = f.sub(x2, x1);
            let inv_den = f.inv(den);
            f.mul(num, inv_den)
        };
        let lam2 = f.mul(lam, lam);
        let t1 = f.sub(lam2, x1);
        let x3 = f.sub(t1, x2);
        let dx = f.sub(x1, x3);
        let ldx = f.mul(lam, dx);
        let y3 = f.sub(ldx, y1);
        Some([x3, y3])
    }

    pub fn scalar_mul_counted(
        &self,
        pt: Option<EcPoint>,
        scalar: u64,
        f: &mut CountedFp,
    ) -> Option<EcPoint> {
        let mut k = scalar % self.order;
        let mut res = None;
        let mut cur = pt;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add_counted(res, cur, f);
            }
            k >>= 1;
            if k > 0 {
                cur = self.add_counted(cur, cur, f);
            }
        }
        res
    }
}
