//! Prime-field arithmetic, short-Weierstrass elliptic curves `E / F_p`,
//! deterministic `SplitMix64` PRNG, and Semaev summation polynomials `f_3, f_4`.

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

    pub fn next_range(&mut self, upper: u64) -> u64 {
        assert!(upper > 0);
        self.next_u64() % upper
    }
}

pub fn is_prime(n: i64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n % 2 == 0 || n % 3 == 0 {
        return false;
    }
    let mut d = 5i64;
    while d * d <= n {
        if n % d == 0 || n % (d + 2) == 0 {
            return false;
        }
        d += 6;
    }
    true
}

#[inline]
pub fn mod_norm(x: i64, p: i64) -> i64 {
    let r = x % p;
    if r < 0 {
        r + p
    } else {
        r
    }
}

#[inline]
pub fn mod_add(a: i64, b: i64, p: i64) -> i64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
pub fn mod_sub(a: i64, b: i64, p: i64) -> i64 {
    let d = a - b;
    if d < 0 {
        d + p
    } else {
        d
    }
}

#[inline]
pub fn mod_mul(a: i64, b: i64, p: i64) -> i64 {
    (((a as i128) * (b as i128)) % (p as i128)) as i64
}

pub fn mod_pow(mut base: i64, mut exp: i64, p: i64) -> i64 {
    base = mod_norm(base, p);
    let mut acc = 1i64;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: i64, p: i64) -> Option<i64> {
    let a = mod_norm(a, p);
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i64, 1i64);
    let (mut r, mut new_r) = (p, a);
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
        None
    } else {
        Some(if t < 0 { t + p } else { t })
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointFp {
    Infinity,
    Affine(i64, i64),
}

#[derive(Clone, Debug)]
pub struct CurveFp {
    pub p: i64,
    pub a: i64,
    pub b: i64,
}

impl CurveFp {
    pub fn new(p: i64, a: i64, b: i64) -> Option<Self> {
        let a = mod_norm(a, p);
        let b = mod_norm(b, p);
        let a3 = mod_mul(a, mod_mul(a, a, p), p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27 % p, b2, p), p);
        if disc == 0 {
            None
        } else {
            Some(Self { p, a, b })
        }
    }

    pub fn on_curve(&self, pt: PointFp) -> bool {
        match pt {
            PointFp::Infinity => true,
            PointFp::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let rhs = mod_add(
                    mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Infinity => PointFp::Infinity,
            PointFp::Affine(x, y) => {
                if y == 0 {
                    PointFp::Affine(x, 0)
                } else {
                    PointFp::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp) -> PointFp {
        match (p1, p2) {
            (PointFp::Infinity, q) => q,
            (p, PointFp::Infinity) => p,
            (PointFp::Affine(x1, y1), PointFp::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return PointFp::Infinity;
                    }
                    // Tangent slope (3 x1^2 + a) / (2 y1)
                    let num = mod_add(
                        mod_mul(3 % self.p, mod_mul(x1, x1, self.p), self.p),
                        self.a,
                        self.p,
                    );
                    let den = mod_inv(mod_mul(2, y1, self.p), self.p).unwrap();
                    let lam = mod_mul(num, den, self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    PointFp::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_inv(mod_sub(x2, x1, self.p), self.p).unwrap();
                    let lam = mod_mul(num, den, self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    PointFp::Affine(x3, y3)
                }
            }
        }
    }

    pub fn sub(&self, p1: PointFp, p2: PointFp) -> PointFp {
        self.add(p1, self.neg(p2))
    }

    pub fn scalar_mul(&self, mut k: i64, pt: PointFp) -> PointFp {
        if k == 0 {
            return PointFp::Infinity;
        }
        let mut base = if k < 0 {
            k = -k;
            self.neg(pt)
        } else {
            pt
        };
        let mut acc = PointFp::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Enumerate all points in `E(F_p)` (including `Infinity`).
    pub fn enumerate_points(&self) -> Vec<PointFp> {
        let mut qr_root = vec![-1i64; self.p as usize];
        for y in 0..=(self.p / 2) {
            let sq = mod_mul(y, y, self.p) as usize;
            qr_root[sq] = y;
        }
        let mut pts = vec![PointFp::Infinity];
        for x in 0..self.p {
            let x2 = mod_mul(x, x, self.p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            let y = qr_root[rhs as usize];
            if y == 0 {
                pts.push(PointFp::Affine(x, 0));
            } else if y > 0 {
                pts.push(PointFp::Affine(x, y));
                pts.push(PointFp::Affine(x, self.p - y));
            }
        }
        pts
    }

    /// Canonical non-2-torsion representative points sorted by increasing `x`,
    /// taking the representative with `1 <= y <= (p - 1) / 2`.
    pub fn canonical_x_points(&self) -> Vec<(i64, i64)> {
        let mut out = Vec::new();
        for pt in self.enumerate_points() {
            if let PointFp::Affine(x, y) = pt {
                if y > 0 && y <= (self.p - 1) / 2 {
                    out.push((x, y));
                }
            }
        }
        out.sort_by_key(|t| t.0);
        out
    }
}

/// Exact integer Semaev `f_3(x_1, x_2, x_3)` before modular reduction:
/// `(x_1 - x_2)^2 x_3^2 - 2 ((x_1 + x_2)(x_1 x_2 + A) + 2 B) x_3 + (x_1 x_2 - A)^2 - 4 B (x_1 + x_2)`.
pub fn semaev_f3_i128(x1: i64, x2: i64, x3: i64, a: i64, b: i64) -> i128 {
    let (x1, x2, x3, a, b) = (x1 as i128, x2 as i128, x3 as i128, a as i128, b as i128);
    let c2 = (x1 - x2) * (x1 - x2);
    let c1 = -2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b);
    let c0 = (x1 * x2 - a) * (x1 * x2 - a) - 4 * b * (x1 + x2);
    c2 * x3 * x3 + c1 * x3 + c0
}

pub fn semaev_f3_coeffs_mod(x1: i64, x2: i64, a: i64, b: i64, p: i64) -> (i64, i64, i64) {
    let dx = mod_sub(x1, x2, p);
    let c2 = mod_mul(dx, dx, p);
    let sum = mod_add(x1, x2, p);
    let prod = mod_mul(x1, x2, p);
    let inner = mod_add(mod_mul(sum, mod_add(prod, a, p), p), mod_mul(2, b, p), p);
    let c1 = mod_sub(0, mod_mul(2, inner, p), p);
    let p_minus_a = mod_sub(prod, a, p);
    let c0 = mod_sub(
        mod_mul(p_minus_a, p_minus_a, p),
        mod_mul(mod_mul(4 % p, b, p), sum, p),
        p,
    );
    (c2, c1, c0)
}

pub fn semaev_f3_mod(x1: i64, x2: i64, x3: i64, a: i64, b: i64, p: i64) -> i64 {
    mod_norm((semaev_f3_i128(x1, x2, x3, a, b) % (p as i128)) as i64, p)
}

/// Semaev 4-argument summation polynomial `f_4(x_1, x_2, x_3, x_4) mod p`:
/// Sylvester resultant `Res_Z(f_3(x_1, x_2, Z), f_3(x_3, x_4, Z)) mod p`.
pub fn semaev_f4_mod(x1: i64, x2: i64, x3: i64, x4: i64, a: i64, b: i64, p: i64) -> i64 {
    let (a2, a1, a0) = semaev_f3_coeffs_mod(x1, x2, a, b, p);
    let (b2, b1, b0) = semaev_f3_coeffs_mod(x3, x4, a, b, p);
    // Res = (a2 b0 - a0 b2)^2 - (a2 b1 - a1 b2)(a1 b0 - a0 b1)
    let u = mod_sub(mod_mul(a2, b0, p), mod_mul(a0, b2, p), p);
    let v = mod_sub(mod_mul(a2, b1, p), mod_mul(a1, b2, p), p);
    let w = mod_sub(mod_mul(a1, b0, p), mod_mul(a0, b1, p), p);
    mod_sub(mod_mul(u, u, p), mod_mul(v, w, p), p)
}

/// Deterministic search for a prime-order ordinary curve (`order == r` prime, `r != p`, `a != 0`, `b != 0`)
/// together with a generator `G`.
pub fn find_prime_order_curve(
    p_start: i64,
    rng: &mut SplitMix64,
    avoid_orders: &[i64],
) -> (CurveFp, i64, PointFp) {
    let mut p = p_start;
    loop {
        while !is_prime(p) {
            p += 1;
        }
        for _ in 0..80 {
            let a = (rng.next_range((p - 1) as u64) as i64) + 1;
            let b = (rng.next_range((p - 1) as u64) as i64) + 1;
            let Some(curve) = CurveFp::new(p, a, b) else {
                continue;
            };
            let pts = curve.enumerate_points();
            let ord = pts.len() as i64;
            if ord == p || ord < 17 || !is_prime(ord) || avoid_orders.contains(&ord) {
                continue;
            }
            for &pt in &pts {
                if let PointFp::Affine(_, y) = pt {
                    if y != 0 {
                        debug_assert_eq!(curve.scalar_mul(ord, pt), PointFp::Infinity);
                        return (curve, ord, pt);
                    }
                }
            }
        }
        p += 2;
    }
}

pub fn binom(n: usize, k: usize) -> u64 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut res: u128 = 1;
    for i in 1..=k {
        res = res * ((n + 1 - i) as u128) / (i as u128);
    }
    res as u64
}

pub fn sum_binom_le(n: usize, d: usize) -> u64 {
    (0..=d.min(n)).map(|k| binom(n, k)).sum()
}

pub fn ols_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    let mut ss_tot = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
        ss_tot += (y - my) * (y - my);
    }
    let slope = if den > 0.0 { num / den } else { 0.0 };
    let intercept = my - slope * mx;
    let mut ss_res = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        ss_res += err * err;
    }
    let r2 = if ss_tot > 0.0 {
        1.0 - ss_res / ss_tot
    } else {
        1.0
    };
    (slope, r2)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn semaev_f3_and_f4_vanish_on_planted_curve_sums() {
        let curve = CurveFp::new(347, 7, 19).unwrap();
        let x_pts = curve.canonical_x_points();
        let p1 = PointFp::Affine(x_pts[0].0, x_pts[0].1);
        let p2 = PointFp::Affine(x_pts[1].0, x_pts[1].1);
        let p3 = PointFp::Affine(x_pts[2].0, x_pts[2].1);
        let p12 = curve.add(p1, p2);
        if let PointFp::Affine(x12, _) = p12 {
            assert_eq!(
                semaev_f3_mod(x_pts[0].0, x_pts[1].0, x12, curve.a, curve.b, curve.p),
                0
            );
        }
        let r = curve.add(p12, p3);
        if let PointFp::Affine(xr, _) = r {
            assert_eq!(
                semaev_f4_mod(
                    x_pts[0].0,
                    x_pts[1].0,
                    x_pts[2].0,
                    xr,
                    curve.a,
                    curve.b,
                    curve.p
                ),
                0
            );
        }
    }
}
