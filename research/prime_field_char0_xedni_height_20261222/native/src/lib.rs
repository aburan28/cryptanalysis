#![forbid(unsafe_code)]

use std::fmt::Write as _;

/// Deterministic SplitMix64 PRNG for zero-dependency reproducible sampling.
#[derive(Clone, Debug)]
pub struct Rng {
    state: u64,
}

impl Rng {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        self.next_u64() % bound
    }
}

/// Exact gcd on non-negative u128 values.
pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Exact gcd on i128 values (always non-negative).
pub fn gcd_i128(a: i128, b: i128) -> i128 {
    gcd_u128(a.unsigned_abs(), b.unsigned_abs()) as i128
}

/// Integer square root if `n` is a perfect square.
pub fn isqrt_exact(n: i128) -> Option<i128> {
    if n < 0 {
        return None;
    }
    if n <= 1 {
        return Some(n);
    }
    let u = n as u128;
    let mut r = (u as f64).sqrt() as u128;
    while r.saturating_mul(r) > u {
        r -= 1;
    }
    while (r + 1).saturating_mul(r + 1) <= u {
        r += 1;
    }
    if r * r == u {
        Some(r as i128)
    } else {
        None
    }
}

/// Reduced rational number `num / den` with `den > 0`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Rat {
    pub num: i128,
    pub den: i128,
}

impl Rat {
    pub fn new(num: i128, den: i128) -> Self {
        assert!(den != 0, "zero denominator");
        if num == 0 {
            return Self { num: 0, den: 1 };
        }
        let (n, d) = if den < 0 { (-num, -den) } else { (num, den) };
        let g = gcd_i128(n, d);
        Self {
            num: n / g,
            den: d / g,
        }
    }

    pub fn naive_height(&self) -> f64 {
        let m = self.num.unsigned_abs().max(self.den.unsigned_abs()).max(1);
        (m as f64).ln()
    }

    pub fn to_mod_p(&self, p: u64) -> Option<u64> {
        let d = mod_p_i128(self.den, p);
        if d == 0 {
            return None;
        }
        let inv = mod_inv(d, p)?;
        let n = mod_p_i128(self.num, p);
        Some(mul_mod(n, inv, p))
    }

    pub fn checked_add(self, rhs: Self) -> Option<Self> {
        let g = gcd_i128(self.den, rhs.den);
        let a = self.num.checked_mul(rhs.den / g)?;
        let b = rhs.num.checked_mul(self.den / g)?;
        let num = a.checked_add(b)?;
        let den = (self.den / g).checked_mul(rhs.den)?;
        Some(Self::new(num, den))
    }

    pub fn checked_sub(self, rhs: Self) -> Option<Self> {
        self.checked_add(Self {
            num: -rhs.num,
            den: rhs.den,
        })
    }

    pub fn checked_mul(self, rhs: Self) -> Option<Self> {
        let g1 = gcd_i128(self.num, rhs.den);
        let g2 = gcd_i128(rhs.num, self.den);
        let num = (self.num / g1).checked_mul(rhs.num / g2)?;
        let den = (self.den / g2).checked_mul(rhs.den / g1)?;
        Some(Self::new(num, den))
    }

    pub fn checked_div(self, rhs: Self) -> Option<Self> {
        if rhs.num == 0 {
            return None;
        }
        self.checked_mul(Self::new(rhs.den, rhs.num))
    }
}

/// Rational affine point on `y^2 = x^3 + A x + B` over Q.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct QPoint {
    pub x: Rat,
    pub y: Rat,
}

impl QPoint {
    pub fn on_curve(&self, a: i128, b: i128) -> bool {
        let y2 = match self.y.checked_mul(self.y) {
            Some(v) => v,
            None => return false,
        };
        let x2 = match self.x.checked_mul(self.x) {
            Some(v) => v,
            None => return false,
        };
        let x3 = match x2.checked_mul(self.x) {
            Some(v) => v,
            None => return false,
        };
        let ax = match Rat::new(a, 1).checked_mul(self.x) {
            Some(v) => v,
            None => return false,
        };
        let rhs = match x3.checked_add(ax).and_then(|v| v.checked_add(Rat::new(b, 1))) {
            Some(v) => v,
            None => return false,
        };
        y2 == rhs
    }

    pub fn to_mod_p(&self, p: u64) -> Option<FpPoint> {
        let x = self.x.to_mod_p(p)?;
        let y = self.y.to_mod_p(p)?;
        Some(FpPoint::Affine { x, y })
    }
}

/// Exact sum `P + Q` over Q (returns `None` on overflow, `Some(None)` for point at infinity).
pub fn q_add(a: i128, p: QPoint, q: QPoint) -> Option<Option<QPoint>> {
    if p.x == q.x {
        if p.y != q.y || p.y.num == 0 {
            return Some(None);
        }
        // doubling
        let x2 = p.x.checked_mul(p.x)?;
        let num = Rat::new(3, 1).checked_mul(x2)?.checked_add(Rat::new(a, 1))?;
        let den = Rat::new(2, 1).checked_mul(p.y)?;
        let lam = num.checked_div(den)?;
        let x3 = lam.checked_mul(lam)?.checked_sub(p.x)?.checked_sub(q.x)?;
        let y3 = lam.checked_mul(p.x.checked_sub(x3)?)?.checked_sub(p.y)?;
        return Some(Some(QPoint { x: x3, y: y3 }));
    }
    let lam = q.y.checked_sub(p.y)?.checked_div(q.x.checked_sub(p.x)?)?;
    let x3 = lam.checked_mul(lam)?.checked_sub(p.x)?.checked_sub(q.x)?;
    let y3 = lam.checked_mul(p.x.checked_sub(x3)?)?.checked_sub(p.y)?;
    Some(Some(QPoint { x: x3, y: y3 }))
}

/// Exact check whether 3 distinct affine Q-rational points satisfy `p1 + p2 + p3 = O` in `E(Q)`.
/// For distinct affine points on a cubic, `p1 + p2 + p3 = O` iff `p1, p2, p3` are collinear.
pub fn q_collinear_triple(p1: QPoint, p2: QPoint, p3: QPoint) -> bool {
    if p1.x == p2.x || p1.x == p3.x || p2.x == p3.x {
        return false; // for distinct affine points sharing x, P + (-P) = O so third cannot be O
    }
    let dy21 = match p2.y.checked_sub(p1.y) {
        Some(v) => v,
        None => return false,
    };
    let dx31 = match p3.x.checked_sub(p1.x) {
        Some(v) => v,
        None => return false,
    };
    let dy31 = match p3.y.checked_sub(p1.y) {
        Some(v) => v,
        None => return false,
    };
    let dx21 = match p2.x.checked_sub(p1.x) {
        Some(v) => v,
        None => return false,
    };
    match (dy21.checked_mul(dx31), dy31.checked_mul(dx21)) {
        (Some(l), Some(r)) => l == r,
        _ => false,
    }
}

/// Arithmetic modulo prime `p` (`p < 2^32`).
#[inline]
pub fn mod_p_i128(v: i128, p: u64) -> u64 {
    let pi = p as i128;
    let r = v % pi;
    if r < 0 {
        (r + pi) as u64
    } else {
        r as u64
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
        a + p - b
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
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

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        None
    } else {
        Some(pow_mod(a, p - 2, p))
    }
}

/// Tonelli-Shanks square root mod odd prime `p`.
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
            if i == m {
                return None;
            }
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FpPoint {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl CurveFp {
    pub fn is_nonsingular(&self) -> bool {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let disc = add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p);
        disc != 0
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn on_curve(&self, pt: FpPoint) -> bool {
        match pt {
            FpPoint::Infinity => true,
            FpPoint::Affine { x, y } => mul_mod(y, y, self.p) == self.rhs(x),
        }
    }

    pub fn add(&self, p1: FpPoint, p2: FpPoint) -> FpPoint {
        let p = self.p;
        match (p1, p2) {
            (FpPoint::Infinity, q) | (q, FpPoint::Infinity) => q,
            (FpPoint::Affine { x: x1, y: y1 }, FpPoint::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return FpPoint::Infinity;
                    }
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, p), p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let inv = mod_inv(den, p).expect("nonsingular doubling");
                    let lam = mul_mod(num, inv, p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    FpPoint::Affine { x: x3, y: y3 }
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let inv = mod_inv(den, p).expect("distinct x");
                    let lam = mul_mod(num, inv, p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    FpPoint::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    pub fn order_exact(&self) -> u64 {
        let mut count = 1u64; // infinity
        let p = self.p;
        for x in 0..p {
            let v = self.rhs(x);
            if v == 0 {
                count += 1;
            } else if pow_mod(v, (p - 1) / 2, p) == 1 {
                count += 2;
            }
        }
        count
    }

    pub fn random_affine_points(&self, k: usize, rng: &mut Rng) -> Vec<FpPoint> {
        let mut pts = Vec::with_capacity(k);
        let mut seen_x = Vec::with_capacity(k);
        while pts.len() < k {
            let x = rng.gen_range(self.p);
            if seen_x.contains(&x) {
                continue;
            }
            let rhs = self.rhs(x);
            if let Some(y) = mod_sqrt(rhs, self.p) {
                let pick_neg = (rng.next_u64() & 1) == 1 && y != 0;
                let yy = if pick_neg { self.p - y } else { y };
                pts.push(FpPoint::Affine { x, y: yy });
                seen_x.push(x);
            }
        }
        pts
    }
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    let mut d = 3u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 2;
    }
    true
}

/// Sample a generic prime-order curve `y^2 = x^3 + a x + b` over `F_p`.
pub fn sample_prime_order_curve(p: u64, rng: &mut Rng) -> (CurveFp, u64) {
    loop {
        let a = rng.gen_range(p - 1) + 1;
        let b = rng.gen_range(p - 1) + 1;
        let curve = CurveFp { p, a, b };
        if !curve.is_nonsingular() {
            continue;
        }
        let n = curve.order_exact();
        if is_prime_u64(n) {
            return (curve, n);
        }
    }
}

/// 3D LLL lattice reduction on integer basis rows `[[i128; 3]; 3]`.
/// Returns `(reduced_basis, fp_ops_charged)`.
pub fn lll_3d(mut basis: [[i128; 3]; 3]) -> ([[i128; 3]; 3], u64) {
    let mut ops = 0u64;
    let delta = 0.75_f64;

    let dot_f = |u: [i128; 3], v: [i128; 3]| -> f64 {
        (u[0] as f64) * (v[0] as f64)
            + (u[1] as f64) * (v[1] as f64)
            + (u[2] as f64) * (v[2] as f64)
    };

    let gram_schmidt = |b: &[[i128; 3]; 3]| -> ([[f64; 3]; 3], [[f64; 3]; 3], [f64; 3]) {
        let mut bs = [[0.0_f64; 3]; 3];
        let mut mu = [[0.0_f64; 3]; 3];
        let mut norm = [0.0_f64; 3];
        for i in 0..3 {
            let mut v = [b[i][0] as f64, b[i][1] as f64, b[i][2] as f64];
            for j in 0..i {
                let d = (b[i][0] as f64) * bs[j][0]
                    + (b[i][1] as f64) * bs[j][1]
                    + (b[i][2] as f64) * bs[j][2];
                mu[i][j] = if norm[j] > 0.0 { d / norm[j] } else { 0.0 };
                for c in 0..3 {
                    v[c] -= mu[i][j] * bs[j][c];
                }
            }
            mu[i][i] = 1.0;
            bs[i] = v;
            norm[i] = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        }
        (bs, mu, norm)
    };

    let mut k = 1usize;
    let mut iters = 0u64;
    while k < 3 && iters < 500 {
        iters += 1;
        let (_bs, mut mu, norm) = gram_schmidt(&basis);
        ops += 27;
        for j in (0..k).rev() {
            let q = mu[k][j].round() as i128;
            if q != 0 {
                let row_j = basis[j];
                for (dst, src) in basis[k].iter_mut().zip(row_j.iter()) {
                    *dst -= q * *src;
                }
                let mu_j = mu[j];
                for (dst, src) in mu[k].iter_mut().zip(mu_j.iter()).take(j + 1) {
                    *dst -= (q as f64) * *src;
                }
                ops += 9;
            }
        }
        let lhs = norm[k];
        let rhs = (delta - mu[k][k - 1] * mu[k][k - 1]) * norm[k - 1];
        if lhs + 1e-9 < rhs {
            basis.swap(k, k - 1);
            k = k.saturating_sub(1).max(1);
            ops += 3;
        } else {
            k += 1;
        }
    }
    let _ = dot_f;
    (basis, ops)
}

/// Center integer `v` into `(-p/2, p/2]`.
pub fn center_mod(v: u64, p: u64) -> i128 {
    let vi = v as i128;
    let pi = p as i128;
    if vi > pi / 2 {
        vi - pi
    } else {
        vi
    }
}

/// Lift `(a, b)` mod `p` via the 3D congruence lattice `{(k1*p, k2*p, 0), (a, b, 1)}` (det `p^2`).
/// Returns `(A, B, u, ops)` satisfying `A ≡ u*a (mod p)`, `B ≡ u*b (mod p)`, with `u != 0`.
pub fn lift_curve_3d_lll(a: u64, b: u64, p: u64) -> (i128, i128, i128, u64) {
    let pi = p as i128;
    let basis = [[pi, 0, 0], [0, pi, 0], [a as i128, b as i128, 1]];
    let (red, ops) = lll_3d(basis);
    // Choose the shortest vector with u != 0
    let mut best = red[0];
    let mut best_norm = u128::MAX;
    for row in red {
        if row[2] != 0 {
            let norm = row[0].unsigned_abs().max(row[1].unsigned_abs()).max(row[2].unsigned_abs());
            if norm < best_norm {
                best_norm = norm;
                best = row;
            }
        }
    }
    assert!(best[2] != 0, "3D LLL must find nonzero u");
    let (aa, bb, uu) = (best[0], best[1], best[2]);
    debug_assert_eq!(mod_p_i128(aa - uu * (a as i128), p), 0);
    debug_assert_eq!(mod_p_i128(bb - uu * (b as i128), p), 0);
    (aa, bb, uu, ops)
}

/// Find small-height Q-rational points `(u/d^2, v/d^3)` on `y^2 = x^3 + A x + B`.
pub fn find_small_q_points(a: i128, b: i128, u_bound: i128, d_bound: i128) -> Vec<QPoint> {
    let mut pts = Vec::new();
    let mut seen = Vec::new();
    for d in 1..=d_bound {
        let d2 = d * d;
        let d3 = d2 * d;
        let d4 = d2 * d2;
        let d6 = d4 * d2;
        for u in -u_bound..=u_bound {
            if gcd_i128(u, d) != 1 {
                continue;
            }
            let rhs = u * u * u + a * u * d4 + b * d6;
            if let Some(v) = isqrt_exact(rhs) {
                let x = Rat::new(u, d2);
                if seen.contains(&x) {
                    continue;
                }
                seen.push(x);
                pts.push(QPoint {
                    x,
                    y: Rat::new(v, d3),
                });
                if v != 0 {
                    pts.push(QPoint {
                        x,
                        y: Rat::new(-v, d3),
                    });
                }
            }
        }
    }
    pts
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub primes: Vec<u64>,
    pub instances: usize,
    pub small_coeff_bound: i128,
    pub small_x_num_bound: i128,
    pub small_x_den_bound: i128,
    pub fb_size: usize,
    pub seed_small_coeff: u64,
    pub seed_random_lll: u64,
    pub seed_generic_null_a: u64,
    pub seed_generic_null_b: u64,
    pub seed_planted_control: u64,
}

impl Default for SeedsConfig {
    fn default() -> Self {
        Self {
            primes: vec![1009, 4099, 16411, 65537],
            instances: 20,
            small_coeff_bound: 20,
            small_x_num_bound: 40,
            small_x_den_bound: 3,
            fb_size: 10,
            seed_small_coeff: 2026122201,
            seed_random_lll: 2026122202,
            seed_generic_null_a: 2026122203,
            seed_generic_null_b: 2026122204,
            seed_planted_control: 2026122205,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct StratumPrimeStats {
    pub instances: usize,
    pub mean_log_coeff_2d: f64,
    pub mean_log_coeff_lll: f64,
    pub mean_log_x_height: f64,
    pub mean_log_sum_height: f64,
    pub m2_hits: u64,
    pub m2_trials: u64,
    pub m3_hits: u64,
    pub m3_trials: u64,
    pub m3_q_integral: u64,
    pub total_charged_ops: f64,
    pub mean_pollard_rho_ops: f64,
}

impl StratumPrimeStats {
    pub fn m2_rate(&self) -> f64 {
        if self.m2_trials == 0 {
            0.0
        } else {
            (self.m2_hits as f64) / (self.m2_trials as f64)
        }
    }

    pub fn m3_rate(&self) -> f64 {
        if self.m3_trials == 0 {
            0.0
        } else {
            (self.m3_hits as f64) / (self.m3_trials as f64)
        }
    }

    pub fn q_integral_frac(&self) -> Option<f64> {
        if self.m3_hits == 0 {
            None
        } else {
            Some((self.m3_q_integral as f64) / (self.m3_hits as f64))
        }
    }
}

#[derive(Clone, Debug)]
pub struct PrimeResult {
    pub p: u64,
    pub small_coeff: StratumPrimeStats,
    pub random_lll: StratumPrimeStats,
    pub generic_null_a: StratumPrimeStats,
    pub generic_null_b: StratumPrimeStats,
    pub kappa_lll_m2: f64,
    pub kappa_lll_m3: f64,
    pub kappa_small_m2: f64,
    pub kappa_small_m3: f64,
    pub kappa_aa_m2: f64,
    pub kappa_aa_m3: f64,
}

#[derive(Clone, Debug)]
pub struct ExperimentResult {
    pub planted_control_passed: usize,
    pub planted_control_total: usize,
    pub slope_lll_coeff: f64,
    pub slope_2d_coeff: f64,
    pub falsifier_triggered: bool,
    pub falsifier_lll_kappa_hits: usize,
    pub falsifier_small_cost_below_rho: usize,
    pub primes: Vec<PrimeResult>,
}

/// Evaluate exact `m = 2` and `m = 3` mod-`p` relation counts on a factor base.
fn count_relations_fp(curve: &CurveFp, fb: &[FpPoint]) -> (u64, u64, u64, u64, u64) {
    let m = fb.len();
    let xs: Vec<u64> = fb
        .iter()
        .filter_map(|pt| match *pt {
            FpPoint::Affine { x, .. } => Some(x),
            FpPoint::Infinity => None,
        })
        .collect();

    let mut m2_hits = 0u64;
    let mut m2_trials = 0u64;
    let mut m3_hits = 0u64;
    let mut m3_trials = 0u64;
    let mut ops = 0u64;

    for i in 0..m {
        for j in (i + 1)..m {
            let sum_p = curve.add(fb[i], fb[j]);
            ops += 12;
            m2_trials += 1;
            if let FpPoint::Affine { x, .. } = sum_p {
                if xs.contains(&x) {
                    m2_hits += 1;
                }
            }
            for pt_k in fb.iter().skip(j + 1) {
                m3_trials += 1;
                let triple = curve.add(sum_p, *pt_k);
                ops += 12;
                if triple == FpPoint::Infinity {
                    m3_hits += 1;
                }
            }
        }
    }
    (m2_hits, m2_trials, m3_hits, m3_trials, ops)
}

/// Linear regression slope of `ys` against `xs`.
pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (x, y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    if den == 0.0 {
        0.0
    } else {
        num / den
    }
}

/// Verify the planted positive control: `(-2, 3) + (-1, 4) + (4, 9) = O` on `y^2 = x^3 + 17`.
pub fn check_planted_control(primes: &[u64]) -> (usize, usize) {
    let a = 0i128;
    let b = 17i128;
    let p1 = QPoint {
        x: Rat::new(-2, 1),
        y: Rat::new(3, 1),
    };
    let p2 = QPoint {
        x: Rat::new(-1, 1),
        y: Rat::new(4, 1),
    };
    let p3 = QPoint {
        x: Rat::new(4, 1),
        y: Rat::new(9, 1),
    };
    assert!(p1.on_curve(a, b) && p2.on_curve(a, b) && p3.on_curve(a, b));
    assert!(q_collinear_triple(p1, p2, p3));

    let mut passed = 0usize;
    for &p in primes {
        let curve = CurveFp {
            p,
            a: mod_p_i128(a, p),
            b: mod_p_i128(b, p),
        };
        if !curve.is_nonsingular() {
            continue;
        }
        if let (Some(q1), Some(q2), Some(q3)) = (p1.to_mod_p(p), p2.to_mod_p(p), p3.to_mod_p(p)) {
            if curve.on_curve(q1)
                && curve.on_curve(q2)
                && curve.on_curve(q3)
                && curve.add(curve.add(q1, q2), q3) == FpPoint::Infinity
            {
                passed += 1;
            }
        }
    }
    (passed, primes.len())
}

fn collect_small_coeff_pool(cfg: &SeedsConfig) -> Vec<(i128, i128, Vec<QPoint>)> {
    let mut pool = Vec::new();
    let bnd = cfg.small_coeff_bound;
    for a in -bnd..=bnd {
        for b in -bnd..=bnd {
            let disc = 4 * a * a * a + 27 * b * b;
            if disc == 0 {
                continue;
            }
            let pts = find_small_q_points(a, b, cfg.small_x_num_bound, cfg.small_x_den_bound);
            if pts.len() >= cfg.fb_size {
                pool.push((a, b, pts));
            }
        }
    }
    pool
}

fn expected_rho_ops(n: u64) -> f64 {
    (std::f64::consts::FRAC_PI_2 * (n as f64)).sqrt() * 12.0
}

fn safe_kappa(num: f64, den: f64) -> f64 {
    if den == 0.0 {
        if num == 0.0 {
            1.0
        } else {
            f64::INFINITY
        }
    } else {
        num / den
    }
}

pub fn run_experiment(cfg: &SeedsConfig) -> ExperimentResult {
    let (planted_passed, planted_total) = check_planted_control(&cfg.primes);
    let pool = collect_small_coeff_pool(cfg);
    assert!(
        pool.len() >= cfg.instances,
        "small-coeff pool has only {} curves, need {}",
        pool.len(),
        cfg.instances
    );

    let mut rng_small = Rng::new(cfg.seed_small_coeff);
    let mut rng_lll = Rng::new(cfg.seed_random_lll);
    let mut rng_null_a = Rng::new(cfg.seed_generic_null_a);
    let mut rng_null_b = Rng::new(cfg.seed_generic_null_b);

    let mut prime_results = Vec::with_capacity(cfg.primes.len());
    let mut log_ps = Vec::with_capacity(cfg.primes.len());
    let mut log_lll_coeffs = Vec::with_capacity(cfg.primes.len());
    let mut log_2d_coeffs = Vec::with_capacity(cfg.primes.len());

    let mut falsifier_lll_kappa_hits = 0usize;
    let mut falsifier_small_cost_below_rho = 0usize;

    for &p in &cfg.primes {
        let mut sc_stats = StratumPrimeStats::default();
        let mut lll_stats = StratumPrimeStats::default();
        let mut na_stats = StratumPrimeStats::default();
        let mut nb_stats = StratumPrimeStats::default();

        // 1. small_coeff_q_lift
        let mut picked = Vec::with_capacity(cfg.instances);
        while picked.len() < cfg.instances {
            let idx = rng_small.gen_range(pool.len() as u64) as usize;
            if picked.contains(&idx) {
                continue;
            }
            let (a, b, ref pts) = pool[idx];
            let curve = CurveFp {
                p,
                a: mod_p_i128(a, p),
                b: mod_p_i128(b, p),
            };
            if !curve.is_nonsingular() {
                continue;
            }
            // ensure good reduction on all selected points
            if pts.iter().filter(|q| q.to_mod_p(p).is_some()).count() >= cfg.fb_size {
                picked.push(idx);
            }
        }

        let mut sc_sum_h = 0.0;
        let mut sc_sum_h_cnt = 0u64;
        for &idx in &picked {
            let (a, b, ref pts) = pool[idx];
            let curve = CurveFp {
                p,
                a: mod_p_i128(a, p),
                b: mod_p_i128(b, p),
            };
            let n = curve.order_exact();
            let qfb: Vec<QPoint> = pts
                .iter()
                .copied()
                .filter(|q| q.to_mod_p(p).is_some())
                .take(cfg.fb_size)
                .collect();
            let fp_fb: Vec<FpPoint> = qfb.iter().map(|q| q.to_mod_p(p).unwrap()).collect();

            sc_stats.instances += 1;
            let coeff_h = (a.unsigned_abs().max(b.unsigned_abs()).max(1) as f64).ln();
            sc_stats.mean_log_coeff_2d += coeff_h;
            sc_stats.mean_log_coeff_lll += coeff_h;
            sc_stats.mean_log_x_height +=
                qfb.iter().map(|q| q.x.naive_height()).sum::<f64>() / (qfb.len() as f64);

            for i in 0..qfb.len() {
                for j in (i + 1)..qfb.len() {
                    if let Some(Some(s)) = q_add(a, qfb[i], qfb[j]) {
                        sc_sum_h += s.x.naive_height();
                        sc_sum_h_cnt += 1;
                    }
                    let sum_p = curve.add(fp_fb[i], fp_fb[j]);
                    for k in (j + 1)..qfb.len() {
                        if curve.add(sum_p, fp_fb[k]) == FpPoint::Infinity
                            && q_collinear_triple(qfb[i], qfb[j], qfb[k])
                        {
                            sc_stats.m3_q_integral += 1;
                        }
                    }
                }
            }
            let (m2h, m2t, m3h, m3t, ops) = count_relations_fp(&curve, &fp_fb);
            sc_stats.m2_hits += m2h;
            sc_stats.m2_trials += m2t;
            sc_stats.m3_hits += m3h;
            sc_stats.m3_trials += m3t;
            // Charge curve point enumeration + relation search
            sc_stats.total_charged_ops += (ops as f64) + (cfg.fb_size as f64) * 12.0;
            sc_stats.mean_pollard_rho_ops += expected_rho_ops(n);
        }
        sc_stats.mean_log_coeff_2d /= sc_stats.instances as f64;
        sc_stats.mean_log_coeff_lll /= sc_stats.instances as f64;
        sc_stats.mean_log_x_height /= sc_stats.instances as f64;
        sc_stats.mean_log_sum_height = if sc_sum_h_cnt > 0 {
            sc_sum_h / (sc_sum_h_cnt as f64)
        } else {
            0.0
        };
        sc_stats.mean_pollard_rho_ops /= sc_stats.instances as f64;
        let sc_mean_ops = sc_stats.total_charged_ops / (sc_stats.instances as f64);

        // 2. random_lll_lift
        for _ in 0..cfg.instances {
            let (curve, n) = sample_prime_order_curve(p, &mut rng_lll);
            let a0 = center_mod(curve.a, p);
            let b0 = center_mod(curve.b, p);
            let (al, bl, ul, lll_ops) = lift_curve_3d_lll(curve.a, curve.b, p);
            let fb = curve.random_affine_points(cfg.fb_size, &mut rng_lll);
            let (m2h, m2t, m3h, m3t, rel_ops) = count_relations_fp(&curve, &fb);

            let mut xh = 0.0;
            for pt in &fb {
                if let FpPoint::Affine { x, .. } = *pt {
                    xh += (center_mod(x, p).unsigned_abs().max(1) as f64).ln();
                }
            }
            let mut sh = 0.0;
            let mut sh_cnt = 0u64;
            for i in 0..fb.len() {
                for j in (i + 1)..fb.len() {
                    if let FpPoint::Affine { x, .. } = curve.add(fb[i], fb[j]) {
                        sh += (center_mod(x, p).unsigned_abs().max(1) as f64).ln();
                        sh_cnt += 1;
                    }
                }
            }

            lll_stats.instances += 1;
            lll_stats.mean_log_coeff_2d +=
                (a0.unsigned_abs().max(b0.unsigned_abs()).max(1) as f64).ln();
            lll_stats.mean_log_coeff_lll += (al
                .unsigned_abs()
                .max(bl.unsigned_abs())
                .max(ul.unsigned_abs())
                .max(1) as f64)
                .ln();
            lll_stats.mean_log_x_height += xh / (fb.len() as f64);
            lll_stats.mean_log_sum_height += if sh_cnt > 0 { sh / (sh_cnt as f64) } else { 0.0 };
            lll_stats.m2_hits += m2h;
            lll_stats.m2_trials += m2t;
            lll_stats.m3_hits += m3h;
            lll_stats.m3_trials += m3t;
            lll_stats.total_charged_ops += (lll_ops + rel_ops) as f64;
            lll_stats.mean_pollard_rho_ops += expected_rho_ops(n);
        }
        lll_stats.mean_log_coeff_2d /= lll_stats.instances as f64;
        lll_stats.mean_log_coeff_lll /= lll_stats.instances as f64;
        lll_stats.mean_log_x_height /= lll_stats.instances as f64;
        lll_stats.mean_log_sum_height /= lll_stats.instances as f64;
        lll_stats.mean_pollard_rho_ops /= lll_stats.instances as f64;

        // 3. generic_mod_p_null (A and B replicates)
        for (rng, stats) in [
            (&mut rng_null_a, &mut na_stats),
            (&mut rng_null_b, &mut nb_stats),
        ] {
            for _ in 0..cfg.instances {
                let (curve, n) = sample_prime_order_curve(p, rng);
                let a0 = center_mod(curve.a, p);
                let b0 = center_mod(curve.b, p);
                let fb = curve.random_affine_points(cfg.fb_size, rng);
                let (m2h, m2t, m3h, m3t, rel_ops) = count_relations_fp(&curve, &fb);
                let xh = fb
                    .iter()
                    .filter_map(|pt| match *pt {
                        FpPoint::Affine { x, .. } => {
                            Some((center_mod(x, p).unsigned_abs().max(1) as f64).ln())
                        }
                        FpPoint::Infinity => None,
                    })
                    .sum::<f64>()
                    / (fb.len() as f64);

                stats.instances += 1;
                stats.mean_log_coeff_2d +=
                    (a0.unsigned_abs().max(b0.unsigned_abs()).max(1) as f64).ln();
                stats.mean_log_coeff_lll +=
                    (a0.unsigned_abs().max(b0.unsigned_abs()).max(1) as f64).ln();
                stats.mean_log_x_height += xh;
                stats.m2_hits += m2h;
                stats.m2_trials += m2t;
                stats.m3_hits += m3h;
                stats.m3_trials += m3t;
                stats.total_charged_ops += rel_ops as f64;
                stats.mean_pollard_rho_ops += expected_rho_ops(n);
            }
            stats.mean_log_coeff_2d /= stats.instances as f64;
            stats.mean_log_coeff_lll /= stats.instances as f64;
            stats.mean_log_x_height /= stats.instances as f64;
            stats.mean_pollard_rho_ops /= stats.instances as f64;
        }

        let kappa_lll_m2 = safe_kappa(lll_stats.m2_rate(), na_stats.m2_rate());
        let kappa_lll_m3 = safe_kappa(lll_stats.m3_rate(), na_stats.m3_rate());
        let kappa_small_m2 = safe_kappa(sc_stats.m2_rate(), na_stats.m2_rate());
        let kappa_small_m3 = safe_kappa(sc_stats.m3_rate(), na_stats.m3_rate());
        let kappa_aa_m2 = safe_kappa(nb_stats.m2_rate(), na_stats.m2_rate());
        let kappa_aa_m3 = safe_kappa(nb_stats.m3_rate(), na_stats.m3_rate());

        if p >= 4099 && (kappa_lll_m2 >= 2.0 || kappa_lll_m3 >= 2.0) {
            falsifier_lll_kappa_hits += 1;
        }
        if p >= 16411 && sc_mean_ops < sc_stats.mean_pollard_rho_ops {
            falsifier_small_cost_below_rho += 1;
        }

        log_ps.push((p as f64).ln());
        log_lll_coeffs.push(lll_stats.mean_log_coeff_lll);
        log_2d_coeffs.push(lll_stats.mean_log_coeff_2d);

        prime_results.push(PrimeResult {
            p,
            small_coeff: sc_stats,
            random_lll: lll_stats,
            generic_null_a: na_stats,
            generic_null_b: nb_stats,
            kappa_lll_m2,
            kappa_lll_m3,
            kappa_small_m2,
            kappa_small_m3,
            kappa_aa_m2,
            kappa_aa_m3,
        });
    }

    let slope_lll_coeff = ols_slope(&log_ps, &log_lll_coeffs);
    let slope_2d_coeff = ols_slope(&log_ps, &log_2d_coeffs);
    let falsifier_triggered = falsifier_lll_kappa_hits >= 2 || falsifier_small_cost_below_rho >= 1;

    ExperimentResult {
        planted_control_passed: planted_passed,
        planted_control_total: planted_total,
        slope_lll_coeff,
        slope_2d_coeff,
        falsifier_triggered,
        falsifier_lll_kappa_hits,
        falsifier_small_cost_below_rho,
        primes: prime_results,
    }
}

fn fmt_opt_f64(v: Option<f64>) -> String {
    match v {
        Some(x) if x.is_finite() => format!("{x:.6}"),
        _ => "null".to_string(),
    }
}

fn fmt_f64(x: f64) -> String {
    if x.is_finite() {
        format!("{x:.6}")
    } else {
        "null".to_string()
    }
}

fn write_stratum_json(out: &mut String, s: &StratumPrimeStats) {
    let mean_ops = s.total_charged_ops / (s.instances.max(1) as f64);
    let _ = write!(
        out,
        "{{\"instances\":{},\"mean_log_coeff_2d\":{},\"mean_log_coeff_lll\":{},\"mean_log_x_height\":{},\"mean_log_sum_height\":{},\"m2_hits\":{},\"m2_trials\":{},\"m2_rate\":{},\"m3_hits\":{},\"m3_trials\":{},\"m3_rate\":{},\"m3_q_integral\":{},\"q_integral_frac\":{},\"mean_charged_ops\":{},\"mean_pollard_rho_ops\":{}}}",
        s.instances,
        fmt_f64(s.mean_log_coeff_2d),
        fmt_f64(s.mean_log_coeff_lll),
        fmt_f64(s.mean_log_x_height),
        fmt_f64(s.mean_log_sum_height),
        s.m2_hits,
        s.m2_trials,
        fmt_f64(s.m2_rate()),
        s.m3_hits,
        s.m3_trials,
        fmt_f64(s.m3_rate()),
        s.m3_q_integral,
        fmt_opt_f64(s.q_integral_frac()),
        fmt_f64(mean_ops),
        fmt_f64(s.mean_pollard_rho_ops),
    );
}

pub fn result_to_json(res: &ExperimentResult) -> String {
    let mut out = String::new();
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"experiment_id\": \"CHAR0-XEDNI-HEIGHT-20261222\",");
    let _ = writeln!(
        out,
        "  \"planted_control\": {{\"passed\": {}, \"total\": {}}},",
        res.planted_control_passed, res.planted_control_total
    );
    let _ = writeln!(
        out,
        "  \"slope_lll_coeff\": {},",
        fmt_f64(res.slope_lll_coeff)
    );
    let _ = writeln!(
        out,
        "  \"slope_2d_coeff\": {},",
        fmt_f64(res.slope_2d_coeff)
    );
    let _ = writeln!(
        out,
        "  \"falsifier\": {{\"triggered\": {}, \"lll_kappa_hits_ge_2\": {}, \"small_cost_below_rho\": {}}},",
        res.falsifier_triggered, res.falsifier_lll_kappa_hits, res.falsifier_small_cost_below_rho
    );
    let _ = writeln!(out, "  \"primes\": [");
    for (idx, pr) in res.primes.iter().enumerate() {
        let _ = write!(out, "    {{\"p\": {}, ", pr.p);
        let _ = write!(out, "\"kappa_lll_m2\": {}, \"kappa_lll_m3\": {}, \"kappa_small_m2\": {}, \"kappa_small_m3\": {}, \"kappa_aa_m2\": {}, \"kappa_aa_m3\": {}, ",
            fmt_f64(pr.kappa_lll_m2), fmt_f64(pr.kappa_lll_m3), fmt_f64(pr.kappa_small_m2), fmt_f64(pr.kappa_small_m3), fmt_f64(pr.kappa_aa_m2), fmt_f64(pr.kappa_aa_m3));
        let _ = write!(out, "\"small_coeff_q_lift\": ");
        write_stratum_json(&mut out, &pr.small_coeff);
        let _ = write!(out, ", \"random_lll_lift\": ");
        write_stratum_json(&mut out, &pr.random_lll);
        let _ = write!(out, ", \"generic_mod_p_null_a\": ");
        write_stratum_json(&mut out, &pr.generic_null_a);
        let _ = write!(out, ", \"generic_mod_p_null_b\": ");
        write_stratum_json(&mut out, &pr.generic_null_b);
        let comma = if idx + 1 == res.primes.len() { "" } else { "," };
        let _ = writeln!(out, "}}{comma}");
    }
    let _ = writeln!(out, "  ]");
    let _ = writeln!(out, "}}");
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn planted_control_all_primes() {
        let primes = [1009, 4099, 16411, 65537];
        let (passed, total) = check_planted_control(&primes);
        assert_eq!(passed, total);
        assert_eq!(total, 4);
    }

    #[test]
    fn lll_congruence_and_shortness() {
        let mut rng = Rng::new(42);
        for &p in &[1009u64, 4099, 16411, 65537] {
            let (curve, _n) = sample_prime_order_curve(p, &mut rng);
            let (a, b, u, ops) = lift_curve_3d_lll(curve.a, curve.b, p);
            assert!(ops > 0);
            assert!(u != 0);
            assert_eq!(mod_p_i128(a - u * (curve.a as i128), p), 0);
            assert_eq!(mod_p_i128(b - u * (curve.b as i128), p), 0);
            let max_c = a.unsigned_abs().max(b.unsigned_abs()).max(u.unsigned_abs());
            assert!(
                (max_c as f64) < (p as f64),
                "LLL lift must be strictly shorter than p={p}, got {max_c}"
            );
        }
    }

    #[test]
    fn q_collinear_matches_q_add() {
        let p1 = QPoint {
            x: Rat::new(-2, 1),
            y: Rat::new(3, 1),
        };
        let p2 = QPoint {
            x: Rat::new(-1, 1),
            y: Rat::new(4, 1),
        };
        let p3 = QPoint {
            x: Rat::new(4, 1),
            y: Rat::new(9, 1),
        };
        let sum = q_add(0, p1, p2).unwrap().unwrap();
        assert_eq!(sum.x, p3.x);
        assert_eq!(sum.y, Rat::new(-p3.y.num, p3.y.den));
        assert!(q_collinear_triple(p1, p2, p3));
    }

    #[test]
    fn mod_sqrt_roundtrip() {
        for &p in &[1009u64, 4099, 16411, 65537] {
            for x in [1u64, 2, 3, 5, 17, 100] {
                let sq = mul_mod(x, x, p);
                let r = mod_sqrt(sq, p).expect("square must have root");
                assert_eq!(mul_mod(r, r, p), sq);
            }
        }
    }
}
