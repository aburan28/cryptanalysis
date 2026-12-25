#![forbid(unsafe_code)]

//! Exact `F_p` arithmetic, affine elliptic curves, univariate polynomials, Cartier operator,
//! Lagrange interpolation-degree meter, and matched 32-partition negation-map Pollard rho.

use std::collections::HashMap;

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { p - (b - a) }
}

#[inline]
pub fn neg_mod(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn inv_mod(a: u64, p: u64) -> u64 {
    assert!(!a.is_multiple_of(p), "inv_mod of 0 mod {p}");
    pow_mod(a, p - 2, p)
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5u64;
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

pub fn smallest_primitive_root(p: u64) -> u64 {
    let mut factors = Vec::new();
    let mut m = p - 1;
    let mut d = 2u64;
    while d * d <= m {
        if m.is_multiple_of(d) {
            factors.push(d);
            while m.is_multiple_of(d) {
                m /= d;
            }
        }
        d += 1;
    }
    if m > 1 {
        factors.push(m);
    }
    for g in 2..p {
        if factors.iter().all(|&q| pow_mod(g, (p - 1) / q, p) != 1) {
            return g;
        }
    }
    panic!("no primitive root for {p}");
}

pub fn sqrt_mod_prime(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if pow_mod(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = pow_mod(n, (p + 1) / 4, p);
        return Some(r.min(p - r));
    }
    // Tonelli-Shanks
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
    loop {
        if t == 1 {
            return Some(r.min(p - r));
        }
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            i += 1;
            assert!(i < m);
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum AffinePoint {
    Infinity,
    Pt(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct FpCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: (u64, u64),
}

impl FpCurve {
    pub fn rhs(&self, x: u64) -> u64 {
        let p = self.p;
        let x2 = mul_mod(x, x, p);
        let x3 = mul_mod(x2, x, p);
        add_mod(add_mod(x3, mul_mod(self.a, x, p), p), self.b, p)
    }

    pub fn is_nonsingular(&self) -> bool {
        let p = self.p;
        let a3 = mul_mod(mul_mod(self.a, self.a, p), self.a, p);
        let b2 = mul_mod(self.b, self.b, p);
        add_mod(mul_mod(4 % p, a3, p), mul_mod(27 % p, b2, p), p) != 0
    }

    pub fn j_is_generic(&self) -> bool {
        // j != 0 iff a != 0; j != 1728 iff b != 0 (when char p > 3)
        !self.a.is_multiple_of(self.p) && !self.b.is_multiple_of(self.p)
    }

    pub fn on_curve(&self, pt: AffinePoint) -> bool {
        match pt {
            AffinePoint::Infinity => true,
            AffinePoint::Pt(x, y) => mul_mod(y, y, self.p) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: AffinePoint) -> AffinePoint {
        match pt {
            AffinePoint::Infinity => AffinePoint::Infinity,
            AffinePoint::Pt(x, y) => AffinePoint::Pt(x, neg_mod(y, self.p)),
        }
    }

    pub fn add_counted(&self, p1: AffinePoint, p2: AffinePoint, fp_muls: &mut u64) -> AffinePoint {
        let p = self.p;
        match (p1, p2) {
            (AffinePoint::Infinity, q) => q,
            (q, AffinePoint::Infinity) => q,
            (AffinePoint::Pt(x1, y1), AffinePoint::Pt(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return AffinePoint::Infinity;
                    }
                    // Tangent slope (3 x1^2 + a) / (2 y1)
                    *fp_muls += 4;
                    let num = add_mod(mul_mod(3 % p, mul_mod(x1, x1, p), p), self.a, p);
                    let den = inv_mod(add_mod(y1, y1, p), p);
                    let lam = mul_mod(num, den, p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    AffinePoint::Pt(x3, y3)
                } else {
                    *fp_muls += 3;
                    let num = sub_mod(y2, y1, p);
                    let den = inv_mod(sub_mod(x2, x1, p), p);
                    let lam = mul_mod(num, den, p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    AffinePoint::Pt(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: AffinePoint, p2: AffinePoint) -> AffinePoint {
        let mut dummy = 0u64;
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: AffinePoint) -> AffinePoint {
        let mut acc = AffinePoint::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn try_new(p: u64, a: u64, b: u64) -> Option<Self> {
        let mut c = Self { p, a: a % p, b: b % p, order: 0, gen: (0, 0) };
        if !c.is_nonsingular() {
            return None;
        }
        let mut count = 1u64; // Infinity
        let mut first_gen: Option<(u64, u64)> = None;
        for x in 0..p {
            let rhs = c.rhs(x);
            if rhs == 0 {
                count += 1;
                if first_gen.is_none() {
                    first_gen = Some((x, 0));
                }
            } else if let Some(y) = sqrt_mod_prime(rhs, p) {
                count += 2;
                if first_gen.is_none() {
                    first_gen = Some((x, y));
                }
            }
        }
        c.order = count;
        c.gen = first_gen?;
        Some(c)
    }

    pub fn mu_b_elements(&self, b_deg: u64) -> Vec<u64> {
        assert!((self.p - 1).is_multiple_of(b_deg));
        let g = smallest_primitive_root(self.p);
        let zeta = pow_mod(g, (self.p - 1) / b_deg, self.p);
        let mut out = Vec::with_capacity(b_deg as usize);
        let mut cur = 1u64;
        for _ in 0..b_deg {
            out.push(cur);
            cur = mul_mod(cur, zeta, self.p);
        }
        out.sort_unstable();
        out.dedup();
        assert_eq!(out.len(), b_deg as usize);
        out
    }

    /// Matched same-target 32-partition negation-map Pollard rho DLP solver (context anchor)
    /// with Bos-Kaihara-Kleinjung-Lenstra fruitless 2-cycle escape (`[2] cur` double step).
    pub fn solve_rho_negation(&self, target: (u64, u64), seed: u64) -> (u64, u64, u64) {
        let n = self.order;
        let p = self.p;
        let g_pt = AffinePoint::Pt(self.gen.0, self.gen.1);
        let q_pt = AffinePoint::Pt(target.0, target.1);
        let mut rng = crate::rng::SplitMix64::from_key("rho_table", &format!("{p}_{n}"), seed, 0);

        let mut group_ops = 0u64;
        let mut fp_muls = 0u64;

        for restart in 0..64u64 {
            let mut steps_a = [0u64; 32];
            let mut steps_b = [0u64; 32];
            let mut steps_p = [AffinePoint::Infinity; 32];

            for idx in 0..32 {
                let mut u = (rng.next_u64() % (n - 1)) + 1;
                let mut v = (rng.next_u64() % (n - 1)) + 1;
                loop {
                    let pt = self.add_counted(self.scalar_mul(u, g_pt), self.scalar_mul(v, q_pt), &mut fp_muls);
                    group_ops += 1;
                    if pt != AffinePoint::Infinity {
                        steps_a[idx] = u;
                        steps_b[idx] = v;
                        steps_p[idx] = pt;
                        break;
                    }
                    u = (u % (n - 1)) + 1;
                    v = (v % (n - 1)) + 1;
                }
            }

            let mut a = (rng.next_u64().wrapping_add(restart) % (n - 1)) + 1;
            let mut b = (rng.next_u64() % (n - 1)) + 1;
            let mut cur = self.add_counted(self.scalar_mul(a, g_pt), self.scalar_mul(b, q_pt), &mut fp_muls);
            group_ops += 2;
            // Canonicalize {X, -X} by y <= (p-1)/2
            if let AffinePoint::Pt(x, y) = cur {
                if y > (p - 1) / 2 {
                    cur = AffinePoint::Pt(x, p - y);
                    a = (n - a) % n;
                    b = (n - b) % n;
                }
            }
            let mut prev = AffinePoint::Infinity;
            let mut seen: HashMap<AffinePoint, (u64, u64)> = HashMap::new();
            for _ in 0..(4 * n + 64) {
                if cur == AffinePoint::Infinity {
                    break;
                }
                if let Some(&(a0, b0)) = seen.get(&cur) {
                    let db = sub_mod(b0, b, n);
                    if db != 0 {
                        let da = sub_mod(a, a0, n);
                        let k = mul_mod(da, inv_mod(db, n), n);
                        assert_eq!(self.scalar_mul(k, g_pt), q_pt, "rho witness check failed");
                        return (k, group_ops, fp_muls);
                    }
                    // Fruitless cycle: restart with fresh step table
                    break;
                }
                seen.insert(cur, (a, b));
                let bucket = match cur {
                    AffinePoint::Pt(x, _) => ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 59) & 31) as usize,
                    AffinePoint::Infinity => 0,
                };
                let mut next_cur = self.add_counted(cur, steps_p[bucket], &mut fp_muls);
                group_ops += 1;
                let mut next_a = add_mod(a, steps_a[bucket], n);
                let mut next_b = add_mod(b, steps_b[bucket], n);
                if let AffinePoint::Pt(x, y) = next_cur {
                    if y > (p - 1) / 2 {
                        next_cur = AffinePoint::Pt(x, p - y);
                        next_a = (n - next_a) % n;
                        next_b = (n - next_b) % n;
                    }
                }
                // Bos-Kaihara-Kleinjung-Lenstra fruitless 2-cycle escape: double cur
                if next_cur == prev {
                    next_cur = self.add_counted(cur, cur, &mut fp_muls);
                    group_ops += 1;
                    next_a = add_mod(a, a, n);
                    next_b = add_mod(b, b, n);
                    if let AffinePoint::Pt(x, y) = next_cur {
                        if y > (p - 1) / 2 {
                            next_cur = AffinePoint::Pt(x, p - y);
                            next_a = (n - next_a) % n;
                            next_b = (n - next_b) % n;
                        }
                    }
                }
                prev = cur;
                cur = next_cur;
                a = next_a;
                b = next_b;
            }
        }
        panic!("rho failed to converge after 64 restarts on p={p}, N={n}");
    }
}

// ---------------- Univariate Polynomials over F_p (low-degree first) ----------------

pub fn up_trim(mut a: Vec<u64>) -> Vec<u64> {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}

pub fn up_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            out[i + j] = add_mod(out[i + j], mul_mod(ai, bj, p), p);
        }
    }
    up_trim(out)
}

pub fn up_pow(mut base: Vec<u64>, mut exp: u64, p: u64) -> Vec<u64> {
    let mut acc = vec![1u64];
    while exp > 0 {
        if exp & 1 == 1 {
            acc = up_mul(&acc, &base, p);
        }
        exp >>= 1;
        if exp > 0 {
            base = up_mul(&base, &base, p);
        }
    }
    acc
}

/// Precompute `F(X) = (X^3 + a X + b)^((p - 1) / 2)` in `F_p[X]`.
/// Returns `(hasse_a_p, f_half)` where `hasse_a_p = [X^(p-1)] F(X) == p + 1 - N (mod p)`.
pub fn precompute_curve_f_half(curve: &FpCurve) -> (u64, Vec<u64>) {
    let p = curve.p;
    let cubic = vec![curve.b, curve.a, 0, 1];
    let f_half = up_pow(cubic, (p - 1) / 2, p);
    let hasse = f_half.get((p - 1) as usize).copied().unwrap_or(0);
    (hasse, f_half)
}

/// Fast exact evaluation of third-kind Cartier defect `delta(P) in F_p` from `f_half = f^((p-1)/2)`:
/// `C(omega_P) - omega_P = delta(P) * (dx / (2y))` where
/// `delta(P) = y_P * sum_{j = p}^{3(p-1)/2} [X^j] f_half * x_P^(j - p) (mod p)`.
pub fn cartier_defect_fast(curve: &FpCurve, f_half: &[u64], pt: (u64, u64)) -> u64 {
    let p = curve.p;
    let (xp, yp) = pt;
    let p_idx = p as usize;
    if f_half.len() <= p_idx {
        return 0;
    }
    let mut acc = 0u64;
    for &coeff in f_half[p_idx..].iter().rev() {
        acc = add_mod(mul_mod(acc, xp, p), coeff, p);
    }
    mul_mod(yp, acc, p)
}

/// Direct full-polynomial Cartier operator verification on
/// `omega_P = (1/2) dx / (x - x_P) + y_P * G_P(x) dx / ((x - x_P)^p (2 y)^p)`
/// where `G_P(x) = (x - x_P)^(p - 1) f(x)^((p - 1)/2)` via `C(g dx) = (-d^(p-1)g / dx^(p-1))^(1/p) dx`.
/// Verifies zero residual pole at `x = x_P` (`g_1 + x_P * g_2 == 1 mod p`) and returns `delta(P)`.
pub fn cartier_defect_direct_poly(curve: &FpCurve, f_half: &[u64], pt: (u64, u64)) -> u64 {
    let p = curve.p;
    let (xp, yp) = pt;
    let lin = vec![neg_mod(xp, p), 1];
    let xm_p1 = up_pow(lin, p - 1, p);
    let g_poly = up_mul(&xm_p1, f_half, p);
    // In char p, -(p-1)! == +1 (mod p) by Wilson's theorem, so [-d^(p-1)/dx^(p-1) G_P]^(1/p)
    // picks out coefficients at indices m * p - 1 for m = 1, 2 (since deg G_P = 5(p-1)/2 < 3p - 1),
    // and over F_p the 1/p-th Frobenius root is the identity!
    let g1 = g_poly.get((p - 1) as usize).copied().unwrap_or(0);
    let g2 = g_poly.get((2 * p - 1) as usize).copied().unwrap_or(0);
    let pole_cancel = add_mod(g1, mul_mod(xp, g2, p), p);
    assert_eq!(pole_cancel, 1, "Cartier residual pole at x_P failed to cancel");
    mul_mod(yp, g2, p)
}

/// Exact univariate Lagrange/Newton interpolation degree over `F_p[T]` on pairwise-distinct
/// evaluation points `(xs[i], ys[i])` (`0 <= i < K <= p`).
/// Returns `0` for identically zero/constant functions (with `-1` convention mapped to `0` for
/// degree-0 constants), and verifies full reconstruction on a spot sample.
pub fn exact_lagrange_degree_fp(xs: &[u64], ys: &[u64], p: u64) -> usize {
    assert_eq!(xs.len(), ys.len());
    let k = xs.len();
    assert!(k >= 1 && (k as u64) <= p);
    // Newton divided differences in O(K^2)
    let mut dd = ys.to_vec();
    for step in 1..k {
        // Batch or direct inverse of (xs[i] - xs[i - step]); note if xs = 1..=K consecutive,
        // xs[i] - xs[i - step] == step (mod p), requiring only ONE inversion per outer step!
        for i in (step..k).rev() {
            let num = sub_mod(dd[i], dd[i - 1], p);
            let den = sub_mod(xs[i], xs[i - step], p);
            dd[i] = mul_mod(num, inv_mod(den, p), p);
        }
    }
    // Note: in Newton form P(T) = sum_{j=0}^{K-1} dd[j] prod_{r=0}^{j-1} (T - xs[r]),
    // the exact degree of P(T) is the largest j with dd[j] != 0!
    let mut deg = 0usize;
    for (j, &c) in dd.iter().enumerate() {
        if c != 0 {
            deg = j;
        }
    }
    // Spot-check Newton evaluation on first, middle, and last points
    for &idx in &[0, k / 2, k - 1] {
        let x = xs[idx];
        let mut val = 0u64;
        for j in (0..=deg).rev() {
            val = add_mod(mul_mod(val, sub_mod(x, xs[j], p), p), dd[j], p);
        }
        assert_eq!(val, ys[idx] % p, "Newton interpolation verification failed");
    }
    deg
}
