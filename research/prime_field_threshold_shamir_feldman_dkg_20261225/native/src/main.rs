#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

// ============================================================================
// SplitMix64 PRNG (deterministic, zero-dependency)
// ============================================================================

#[derive(Clone, Debug)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn range_u64(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    fn nonzero_mod(&mut self, n: u64) -> u64 {
        1 + self.range_u64(n - 1)
    }
}

// ============================================================================
// Exact Modular Arithmetic (u64 modulus with u128 intermediates)
// ============================================================================

#[inline]
fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) + u128::from(b)) % u128::from(m)) as u64
}

#[inline]
fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        (a - b) % m
    } else {
        m - ((b - a) % m)
    }
}

#[inline]
fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
}

fn inv_mod(a: u64, m: u64) -> u64 {
    let a = a % m;
    assert!(a != 0, "inv_mod of zero modulo {m}");
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a);
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "inv_mod: {a} not invertible mod {m}");
    if t < 0 {
        t += i128::from(m);
    }
    t as u64
}

fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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
        d >>= 1;
        s += 1;
    }
    for a in [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a % n == 0 {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 0..s.saturating_sub(1) {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

fn isqrt_u64(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while x.saturating_add(1).saturating_mul(x.saturating_add(1)) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

// ============================================================================
// Short Weierstrass Prime-Order Elliptic Curve E(F_p): y^2 = x^3 + a x + b
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct Point {
    inf: bool,
    x: u64,
    y: u64,
}

impl Point {
    const INFINITY: Point = Point {
        inf: true,
        x: 0,
        y: 0,
    };

    fn affine(x: u64, y: u64) -> Self {
        Self { inf: false, x, y }
    }
}

#[derive(Clone, Debug)]
struct CurveSpec {
    label: String,
    bits: u32,
    p: u64,
    a: u64,
    b: u64,
    n_prime: u64,
    gx: u64,
    gy: u64,
}

impl CurveSpec {
    fn generator(&self) -> Point {
        Point::affine(self.gx, self.gy)
    }

    fn on_curve(&self, pt: Point) -> bool {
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

    fn neg(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            Point::affine(pt.x, self.p - pt.y)
        }
    }

    fn add(&self, p1: Point, p2: Point) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if add_mod(p1.y, p2.y, self.p) == 0 {
                return Point::INFINITY;
            }
            let num = add_mod(mul_mod(3, mul_mod(p1.x, p1.x, self.p), self.p), self.a, self.p);
            let den = mul_mod(2, p1.y, self.p);
            let lam = mul_mod(num, inv_mod(den, self.p), self.p);
            let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), p1.x, self.p), p2.x, self.p);
            let y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, self.p), self.p), p1.y, self.p);
            Point::affine(x3, y3)
        } else {
            let num = sub_mod(p2.y, p1.y, self.p);
            let den = sub_mod(p2.x, p1.x, self.p);
            let lam = mul_mod(num, inv_mod(den, self.p), self.p);
            let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), p1.x, self.p), p2.x, self.p);
            let y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, self.p), self.p), p1.y, self.p);
            Point::affine(x3, y3)
        }
    }

    fn sub(&self, p1: Point, p2: Point) -> Point {
        self.add(p1, self.neg(p2))
    }

    fn mul(&self, mut k: u64, mut base: Point) -> Point {
        k %= self.n_prime;
        let mut acc = Point::INFINITY;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    fn verify_valid_prime_order(&self) {
        assert!(is_prime_u64(self.p), "curve {} p={} not prime", self.label, self.p);
        assert!(
            is_prime_u64(self.n_prime),
            "curve {} n={} not prime",
            self.label,
            self.n_prime
        );
        assert_ne!(
            self.p, self.n_prime,
            "curve {} is anomalous (p == n)",
            self.label
        );
        let a3 = mul_mod(self.a, mul_mod(self.a, self.a, self.p), self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let disc = add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p);
        assert_ne!(disc, 0, "curve {} singular", self.label);
        let g = self.generator();
        assert!(!g.inf && self.on_curve(g), "curve {} G not on curve", self.label);
        assert!(
            self.mul(self.n_prime, g).inf,
            "curve {} [N]G != O",
            self.label
        );
    }
}

// ============================================================================
// Polynomials & Exact Lagrange Interpolation over Z/NZ
// ============================================================================

fn eval_poly_mod(coeffs: &[u64], x: u64, n: u64) -> u64 {
    let mut acc = 0u64;
    for &c in coeffs.iter().rev() {
        acc = add_mod(mul_mod(acc, x, n), c, n);
    }
    acc
}

/// Exact O(t^2) Lagrange interpolation at x = 0 from `points` = [(x_i, y_i)] using
/// partition-of-unity (`lambda_{t-1} = 1 - sum_{i<t-1} lambda_i`) and a single
/// Montgomery batch inversion over Z/NZ (zero wasted 1*x multiplications).
/// Returns (f(0) mod n, counted Z/NZ mul+inv operations).
fn lagrange_at_zero(points: &[(u64, u64)], n: u64) -> (u64, u64) {
    let t = points.len();
    if t == 0 {
        return (0, 0);
    }
    if t == 1 {
        return (points[0].1 % n, 1);
    }
    let m = t - 1; // Only need m = t - 1 weights via k = y_{t-1} + sum_{i<m} lambda_i * (y_i - y_{t-1})
    let mut ops = 0u64;

    // Numerators num_i = prod_{j != i} (-x_j) and denominators den_i = prod_{j != i} (x_i - x_j)
    let neg_x: Vec<u64> = points
        .iter()
        .map(|&(x, _)| {
            let xm = x % n;
            if xm == 0 { 0 } else { n - xm }
        })
        .collect();

    let mut nums = Vec::with_capacity(m);
    let mut dens = Vec::with_capacity(m);
    for i in 0..m {
        let xi = points[i].0 % n;
        let mut num = 1u64;
        let mut den = 1u64;
        let mut first = true;
        for j in 0..t {
            if i == j {
                continue;
            }
            let diff = sub_mod(xi, points[j].0 % n, n);
            if first {
                num = neg_x[j];
                den = diff;
                first = false;
            } else {
                num = mul_mod(num, neg_x[j], n);
                den = mul_mod(den, diff, n);
                ops += 2;
            }
        }
        nums.push(num);
        dens.push(den);
    }

    // Montgomery batch inversion of dens[0..m]: 1 inv + 3*(m - 1) muls (exact, no 1*x ops)
    let mut prefix = Vec::with_capacity(m);
    prefix.push(dens[0]);
    for &d in dens.iter().skip(1) {
        let prev = *prefix.last().unwrap();
        prefix.push(mul_mod(prev, d, n));
        ops += 1;
    }
    let mut inv_acc = inv_mod(*prefix.last().unwrap(), n);
    ops += 1;

    let y_last = points[m].1 % n;
    let mut acc = y_last;
    for i in (0..m).rev() {
        let inv_di = if i == 0 {
            inv_acc
        } else {
            let v = mul_mod(inv_acc, prefix[i - 1], n);
            inv_acc = mul_mod(inv_acc, dens[i], n);
            ops += 2;
            v
        };
        let lam_i = mul_mod(nums[i], inv_di, n);
        let dy = sub_mod(points[i].1 % n, y_last, n);
        let term = mul_mod(lam_i, dy, n);
        acc = add_mod(acc, term, n);
        ops += 2;
    }
    (acc, ops)
}

/// Multiply polynomial `p(x)` by `(x - root)` modulo `n`.
fn poly_mul_linear(poly: &[u64], root: u64, n: u64) -> Vec<u64> {
    let neg_root = if root == 0 { 0 } else { n - (root % n) };
    let mut out = vec![0u64; poly.len() + 1];
    for (i, &c) in poly.iter().enumerate() {
        out[i] = add_mod(out[i], mul_mod(c, neg_root, n), n);
        out[i + 1] = add_mod(out[i + 1], c, n);
    }
    out
}

/// Construct the unique polynomial of degree <= m-1 interpolating `points` mod `n`.
fn lagrange_interpolate_poly(points: &[(u64, u64)], n: u64) -> Vec<u64> {
    let m = points.len();
    let mut res = vec![0u64; m];
    for i in 0..m {
        let (xi, yi) = points[i];
        let mut basis = vec![1u64];
        let mut den = 1u64;
        for (j, &(xj, _)) in points.iter().enumerate() {
            if i == j {
                continue;
            }
            basis = poly_mul_linear(&basis, xj, n);
            den = mul_mod(den, sub_mod(xi, xj, n), n);
        }
        let scale = mul_mod(yi, inv_mod(den, n), n);
        for (deg, &b) in basis.iter().enumerate() {
            res[deg] = add_mod(res[deg], mul_mod(b, scale, n), n);
        }
    }
    res
}

/// Given t-1 shares `shares` = [(x_r, y_r)] (x_r != 0), construct the exact simulator pair:
/// - `f0(x)`: unique degree <= t-1 polynomial with f0(0) = 0 and f0(x_r) = y_r
/// - `l0(x)`: unique degree t-1 vanishing basis with l0(0) = 1 and l0(x_r) = 0
///
/// Every degree <= t-1 polynomial matching `shares` with f(0) = k satisfies
/// `f(x) == f0(x) + k * l0(x) mod n`.
fn build_tminus1_simulator_polys(shares: &[(u64, u64)], n: u64) -> (Vec<u64>, Vec<u64>) {
    let mut pts_f0 = Vec::with_capacity(shares.len() + 1);
    pts_f0.push((0u64, 0u64));
    pts_f0.extend_from_slice(shares);
    let f0 = lagrange_interpolate_poly(&pts_f0, n);

    let mut l0 = vec![1u64];
    let mut den = 1u64;
    for &(xr, _) in shares {
        l0 = poly_mul_linear(&l0, xr, n);
        let neg_xr = n - (xr % n);
        den = mul_mod(den, neg_xr, n);
    }
    let inv_den = inv_mod(den, n);
    for c in &mut l0 {
        *c = mul_mod(*c, inv_den, n);
    }
    (f0, l0)
}

/// Evaluate Feldman/Pedersen commitment check: sum_{j=0}^{t-1} [x^j mod N] C_j
fn eval_commitment_poly(curve: &CurveSpec, commits: &[Point], x: u64) -> Point {
    let mut acc = Point::INFINITY;
    let mut x_pow = 1u64;
    for &c in commits {
        let term = curve.mul(x_pow, c);
        acc = curve.add(acc, term);
        x_pow = mul_mod(x_pow, x, curve.n_prime);
    }
    acc
}

// ============================================================================
// Solvers: Cycle-Free W=16 Pollard Rho (Plain & Negation-Map) + Pollard Kangaroo
// ============================================================================

#[derive(Clone, Debug)]
struct SolveOutcome {
    recovered: u64,
    verified: bool,
    group_ops: u64,
}

#[inline]
fn hash_partition_16(x: u64, salt: u64) -> usize {
    let h = x.wrapping_add(salt).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    ((h ^ (h >> 32)) >> 60) as usize
}

/// W=16 Teske adding-walk Pollard rho with Brent cycle detection (plain, no negation).
fn pollard_rho_w16_plain(
    curve: &CurveSpec,
    target_q: Point,
    rng: &mut SplitMix64,
) -> SolveOutcome {
    let g = curve.generator();
    let n = curve.n_prime;
    if target_q.inf {
        return SolveOutcome {
            recovered: 0,
            verified: true,
            group_ops: 1,
        };
    }

    let mut total_ops = 0u64;
    for _restart in 0..64u64 {
        let salt = rng.next_u64();
        let mut step_pts = [Point::INFINITY; 16];
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];
        for i in 0..16 {
            let a = rng.nonzero_mod(n);
            let b = rng.nonzero_mod(n);
            let p1 = curve.mul(a, g);
            let p2 = curve.mul(b, target_q);
            step_pts[i] = curve.add(p1, p2);
            step_a[i] = a;
            step_b[i] = b;
        }
        // Charge W=16 table setup lightly (16 adds equivalent after precomp, or 16 group ops)
        total_ops += 16;

        let mut a_h = rng.nonzero_mod(n);
        let mut b_h = rng.nonzero_mod(n);
        let mut p_h = curve.add(curve.mul(a_h, g), curve.mul(b_h, target_q));

        let mut a_t = a_h;
        let mut b_t = b_h;
        let mut p_t = p_h;

        let mut power = 1u64;
        let mut lam = 0u64;
        let max_steps = 20 * isqrt_u64(n) + 256;
        for _ in 0..max_steps {
            if lam == power {
                p_t = p_h;
                a_t = a_h;
                b_t = b_h;
                power <<= 1;
                lam = 0;
            }
            let idx = if p_h.inf {
                0
            } else {
                hash_partition_16(p_h.x, salt)
            };
            p_h = curve.add(p_h, step_pts[idx]);
            a_h = add_mod(a_h, step_a[idx], n);
            b_h = add_mod(b_h, step_b[idx], n);
            total_ops += 1;
            lam += 1;

            if p_h == p_t {
                let db = sub_mod(b_h, b_t, n);
                if db != 0 {
                    let da = sub_mod(a_t, a_h, n);
                    let k = mul_mod(da, inv_mod(db, n), n);
                    if curve.mul(k, g) == target_q {
                        return SolveOutcome {
                            recovered: k,
                            verified: true,
                            group_ops: total_ops,
                        };
                    }
                }
                break;
            }
        }
    }
    SolveOutcome {
        recovered: 0,
        verified: false,
        group_ops: total_ops,
    }
}

/// Canonicalize a point under the negation equivalence class (y <= p - y),
/// updating its linear representation (a, b) mod N accordingly.
#[inline]
fn canon_neg(curve: &CurveSpec, pt: Point, a: u64, b: u64) -> (Point, u64, u64) {
    if pt.inf {
        return (pt, a, b);
    }
    let neg_y = curve.p - pt.y;
    if pt.y > neg_y {
        let na = if a == 0 { 0 } else { curve.n_prime - a };
        let nb = if b == 0 { 0 } else { curve.n_prime - b };
        (Point::affine(pt.x, neg_y), na, nb)
    } else {
        (pt, a, b)
    }
}

#[derive(Clone, Copy)]
struct RhoTable {
    pts: [Point; 16],
    a: [u64; 16],
    b: [u64; 16],
}

/// Memoryless 2-cycle-free negation-map step: picks partition `idx = hash(P.x)` and
/// checks 1-step lookahead to escape any fruitless 1-cycle or 2-cycle deterministically
/// (depends ONLY on `pt`, preserving a strictly memoryless walk over E(F_p)/<±1>).
#[inline]
fn neg_step_cyclefree(
    curve: &CurveSpec,
    pt: Point,
    a: u64,
    b: u64,
    table: &RhoTable,
    salt: u64,
) -> (Point, u64, u64, u64) {
    let n = curve.n_prime;
    let base_idx = if pt.inf {
        0
    } else {
        hash_partition_16(pt.x, salt)
    };
    let mut ops = 0u64;
    for probe in 0..16 {
        let idx = (base_idx + probe) & 15;
        let next_p = curve.add(pt, table.pts[idx]);
        let next_a = add_mod(a, table.a[idx], n);
        let next_b = add_mod(b, table.b[idx], n);
        let (cp, ca, cb) = canon_neg(curve, next_p, next_a, next_b);
        ops += 1;
        if cp == pt {
            continue; // escape fruitless 1-cycle
        }
        let next_idx = if cp.inf {
            0
        } else {
            hash_partition_16(cp.x, salt)
        };
        let flipped = !next_p.inf && next_p.y != cp.y;
        if flipped && next_idx == idx {
            continue; // escape fruitless 2-cycle with zero extra group ops!
        }
        return (cp, ca, cb, ops);
    }
    let next_p = curve.add(pt, table.pts[base_idx]);
    let next_a = add_mod(a, table.a[base_idx], n);
    let next_b = add_mod(b, table.b[base_idx], n);
    let (cp, ca, cb) = canon_neg(curve, next_p, next_a, next_b);
    (cp, ca, cb, ops + 1)
}

/// Core W=16 cycle-free negation-map Brent Pollard rho engine given a prebuilt 16-entry step table
/// `step_pts[w] == [step_a[w]]G + [step_b[w]]Q`.
fn pollard_rho_w16_neg_with_table(
    curve: &CurveSpec,
    target_q: Point,
    initial_table: &RhoTable,
    setup_ops: u64,
    rng: &mut SplitMix64,
) -> SolveOutcome {
    let g = curve.generator();
    let n = curve.n_prime;
    if target_q.inf {
        return SolveOutcome {
            recovered: 0,
            verified: true,
            group_ops: 1 + setup_ops,
        };
    }

    let mut total_ops = setup_ops;
    let mut table = *initial_table;

    for restart in 0..128u64 {
        let salt = rng.next_u64();
        if restart > 0 && restart.is_multiple_of(4) {
            let shift = rng.nonzero_mod(n);
            let shift_pt = curve.mul(shift, g);
            for i in 0..16 {
                table.pts[i] = curve.add(table.pts[i], shift_pt);
                table.a[i] = add_mod(table.a[i], shift, n);
            }
            total_ops += 16;
        }

        let a0 = rng.nonzero_mod(n);
        let b0 = rng.nonzero_mod(n);
        let p0 = curve.add(curve.mul(a0, g), curve.mul(b0, target_q));
        let (mut p_h, mut a_h, mut b_h) = canon_neg(curve, p0, a0, b0);

        let mut p_t = p_h;
        let mut a_t = a_h;
        let mut b_t = b_h;

        let mut power = 1u64;
        let mut lam = 0u64;
        let max_steps = 16 * isqrt_u64(n) + 256;

        for _ in 0..max_steps {
            if lam == power {
                p_t = p_h;
                a_t = a_h;
                b_t = b_h;
                power <<= 1;
                lam = 0;
            }
            let (cp, ca, cb, step_ops) =
                neg_step_cyclefree(curve, p_h, a_h, b_h, &table, salt);
            p_h = cp;
            a_h = ca;
            b_h = cb;
            total_ops += step_ops;
            lam += 1;

            if p_h == p_t {
                let db = sub_mod(b_h, b_t, n);
                if db != 0 {
                    let da = sub_mod(a_t, a_h, n);
                    let k = mul_mod(da, inv_mod(db, n), n);
                    if curve.mul(k, g) == target_q {
                        return SolveOutcome {
                            recovered: k,
                            verified: true,
                            group_ops: total_ops,
                        };
                    }
                }
                break;
            }
        }
    }

    SolveOutcome {
        recovered: 0,
        verified: false,
        group_ops: total_ops,
    }
}

/// Bare cold W=16 negation-map Pollard rho on (G, Q).
fn pollard_rho_w16_neg_bare(
    curve: &CurveSpec,
    target_q: Point,
    rng: &mut SplitMix64,
) -> SolveOutcome {
    let g = curve.generator();
    let n = curve.n_prime;
    let mut table = RhoTable {
        pts: [Point::INFINITY; 16],
        a: [0u64; 16],
        b: [0u64; 16],
    };
    for i in 0..16 {
        let a = rng.nonzero_mod(n);
        let b = rng.nonzero_mod(n);
        table.pts[i] = curve.add(curve.mul(a, g), curve.mul(b, target_q));
        table.a[i] = a;
        table.b[i] = b;
    }
    pollard_rho_w16_neg_with_table(curve, target_q, &table, 16, rng)
}

/// Feldman-augmented W=16 negation-map Pollard rho: builds the 16-entry walk table
/// explicitly from the public Feldman commitments C_0..C_{t-1} plus random G-shifts,
/// tracking exact linear coordinates via the (t-1)-share simulator representation
/// C_j = [a_j^{(0)}]G + [ell_j]Q.
fn pollard_rho_w16_neg_feldman(
    curve: &CurveSpec,
    target_q: Point,
    commits: &[Point],
    tminus1_shares: &[(u64, u64)],
    rng: &mut SplitMix64,
) -> SolveOutcome {
    let g = curve.generator();
    let n = curve.n_prime;
    let t = commits.len();
    let (f0, l0) = build_tminus1_simulator_polys(tminus1_shares, n);

    let mut table = RhoTable {
        pts: [Point::INFINITY; 16],
        a: [0u64; 16],
        b: [0u64; 16],
    };
    for i in 0..16 {
        let u = rng.nonzero_mod(n);
        let j1 = i % t;
        let j2 = (i + 1) % t;
        let pt = curve.add(curve.mul(u, g), curve.add(commits[j1], commits[j2]));
        let a = add_mod(u, add_mod(f0[j1], f0[j2], n), n);
        let b = add_mod(l0[j1], l0[j2], n);
        table.pts[i] = pt;
        table.a[i] = a;
        table.b[i] = b;
    }
    pollard_rho_w16_neg_with_table(curve, target_q, &table, 16, rng)
}

/// Lockstep Tame/Wild Pollard Kangaroo solving `target_q = [x]base_g` for `0 <= x < window`
/// in O(sqrt(window)) group operations.
fn pollard_kangaroo(
    curve: &CurveSpec,
    base_g: Point,
    target_q: Point,
    window: u64,
    rng: &mut SplitMix64,
) -> SolveOutcome {
    if target_q.inf {
        return SolveOutcome {
            recovered: 0,
            verified: true,
            group_ops: 1,
        };
    }
    if window <= 8 {
        let mut cur = Point::INFINITY;
        for x in 0..window {
            if cur == target_q {
                return SolveOutcome {
                    recovered: x,
                    verified: true,
                    group_ops: x + 1,
                };
            }
            cur = curve.add(cur, base_g);
        }
        return SolveOutcome {
            recovered: 0,
            verified: false,
            group_ops: window,
        };
    }

    let sw = isqrt_u64(window).max(2);
    let mean_jump = (sw / 2).max(2);
    let max_jump = (2 * mean_jump).max(4);
    let mut total_ops = 0u64;

    for restart in 0..32u64 {
        let salt = rng.next_u64();
        let mut jump_d = [0u64; 16];
        let mut jump_p = [Point::INFINITY; 16];
        for i in 0..16 {
            let d = 1 + rng.range_u64(max_jump);
            jump_d[i] = d;
            jump_p[i] = curve.mul(d, base_g);
        }
        // Lockstep tame (starting at window/2 + small restart jitter) and wild (starting at Q)
        let tame_start = (window / 2 + (restart * 7) % (sw + 1)) % window;
        let mut tame_x = tame_start;
        let mut tame_p = curve.mul(tame_x, base_g);
        let mut wild_d = 0u64;
        let mut wild_p = target_q;

        // Store all visited points in a compact map for tiny sqrt(W) (W <= 1500 -> sqrt(W) <= 38)
        let mut tame_seen: HashMap<Point, u64> = HashMap::new();
        let mut wild_seen: HashMap<Point, u64> = HashMap::new();
        tame_seen.insert(tame_p, tame_x);
        wild_seen.insert(wild_p, wild_d);

        if tame_p == wild_p && curve.mul(tame_x, base_g) == target_q {
            return SolveOutcome {
                recovered: tame_x,
                verified: true,
                group_ops: total_ops + 1,
            };
        }

        let max_iters = 8 * sw + 64;
        for _ in 0..max_iters {
            // 1 tame jump
            let ti = hash_partition_16(tame_p.x, salt);
            tame_p = curve.add(tame_p, jump_p[ti]);
            tame_x = tame_x.wrapping_add(jump_d[ti]);
            total_ops += 1;

            if let Some(&wd) = wild_seen.get(&tame_p) {
                if tame_x >= wd {
                    let cand = tame_x - wd;
                    if cand < window && curve.mul(cand, base_g) == target_q {
                        return SolveOutcome {
                            recovered: cand,
                            verified: true,
                            group_ops: total_ops,
                        };
                    }
                }
            }
            tame_seen.entry(tame_p).or_insert(tame_x);

            // 1 wild jump
            let wi = hash_partition_16(wild_p.x, salt);
            wild_p = curve.add(wild_p, jump_p[wi]);
            wild_d = wild_d.wrapping_add(jump_d[wi]);
            total_ops += 1;

            if let Some(&tx) = tame_seen.get(&wild_p) {
                if tx >= wild_d {
                    let cand = tx - wild_d;
                    if cand < window && curve.mul(cand, base_g) == target_q {
                        return SolveOutcome {
                            recovered: cand,
                            verified: true,
                            group_ops: total_ops,
                        };
                    }
                }
            }
            wild_seen.entry(wild_p).or_insert(wild_d);
        }
    }

    SolveOutcome {
        recovered: 0,
        verified: false,
        group_ops: total_ops,
    }
}

// ============================================================================
// Statistics: OLS Slope, Tie-Aware ROC-AUC, Miller-Madow MI_bc, Welch Z
// ============================================================================

fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        num += dx * (y - my);
        den += dx * dx;
    }
    if den == 0.0 {
        0.0
    } else {
        num / den
    }
}

fn roc_auc(scores: &[f64], labels: &[u8]) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let mut pairs: Vec<(f64, u8)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let n_pos = labels.iter().filter(|&&l| l == 1).count() as f64;
    let n_neg = (labels.len() as f64) - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }

    let mut rank_sum_pos = 0.0;
    let mut i = 0;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for &(_, lbl) in &pairs[i..j] {
            if lbl == 1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    (rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)
}

/// Returns (mi_raw_bits, mi_bc_clamped_bits, mi_mm_signed_bits) using Miller-Madow correction.
fn mutual_info_bc(xs: &[usize], ys: &[usize], kx: usize, ky: usize) -> (f64, f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if n == 0.0 {
        return (0.0, 0.0, 0.0);
    }
    let mut joint = vec![0usize; kx * ky];
    let mut marg_x = vec![0usize; kx];
    let mut marg_y = vec![0usize; ky];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        joint[x * ky + y] += 1;
        marg_x[x] += 1;
        marg_y[y] += 1;
    }
    let mut mi_raw = 0.0;
    for x in 0..kx {
        if marg_x[x] == 0 {
            continue;
        }
        let px = marg_x[x] as f64 / n;
        for y in 0..ky {
            let c = joint[x * ky + y];
            if c == 0 {
                continue;
            }
            let py = marg_y[y] as f64 / n;
            let pxy = c as f64 / n;
            mi_raw += pxy * (pxy / (px * py)).log2();
        }
    }
    let nx_nz = marg_x.iter().filter(|&&c| c > 0).count();
    let ny_nz = marg_y.iter().filter(|&&c| c > 0).count();
    let df = (nx_nz.saturating_sub(1) * ny_nz.saturating_sub(1)) as f64;
    let mm_bias = df / (2.0 * n * std::f64::consts::LN_2);
    let mi_signed = mi_raw - mm_bias;
    (mi_raw, mi_signed.max(0.0), mi_signed)
}

fn welch_z(xs: &[f64], ys: &[f64]) -> f64 {
    let nx = xs.len() as f64;
    let ny = ys.len() as f64;
    let mx = xs.iter().sum::<f64>() / nx;
    let my = ys.iter().sum::<f64>() / ny;
    let vx = xs.iter().map(|&v| (v - mx).powi(2)).sum::<f64>() / (nx - 1.0);
    let vy = ys.iter().map(|&v| (v - my).powi(2)).sum::<f64>() / (ny - 1.0);
    let se = (vx / nx + vy / ny).sqrt();
    if se == 0.0 {
        0.0
    } else {
        (mx - my) / se
    }
}

// ============================================================================
// Minimal Zero-Dep JSON Parser for SEEDS.json
// ============================================================================

#[derive(Clone, Debug)]
enum JsonVal {
    Num(u64),
    Str(String),
    Arr(Vec<JsonVal>),
    Obj(HashMap<String, JsonVal>),
}

impl JsonVal {
    fn as_obj(&self) -> &HashMap<String, JsonVal> {
        match self {
            JsonVal::Obj(m) => m,
            _ => panic!("expected JSON object"),
        }
    }
    fn as_arr(&self) -> &[JsonVal] {
        match self {
            JsonVal::Arr(a) => a,
            _ => panic!("expected JSON array"),
        }
    }
    fn as_u64(&self) -> u64 {
        match self {
            JsonVal::Num(n) => *n,
            _ => panic!("expected JSON integer"),
        }
    }
    fn as_str(&self) -> &str {
        match self {
            JsonVal::Str(s) => s,
            _ => panic!("expected JSON string"),
        }
    }
    fn get(&self, key: &str) -> &JsonVal {
        self.as_obj()
            .get(key)
            .unwrap_or_else(|| panic!("missing JSON key {key}"))
    }
}

struct JsonParser<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> JsonParser<'a> {
    fn new(src: &'a str) -> Self {
        Self {
            bytes: src.as_bytes(),
            pos: 0,
        }
    }

    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }

    fn peek(&mut self) -> u8 {
        self.skip_ws();
        self.bytes[self.pos]
    }

    fn expect(&mut self, ch: u8) {
        self.skip_ws();
        assert_eq!(self.bytes[self.pos], ch, "expected {}", ch as char);
        self.pos += 1;
    }

    fn parse_str(&mut self) -> String {
        self.expect(b'"');
        let mut s = String::new();
        while self.bytes[self.pos] != b'"' {
            let b = self.bytes[self.pos];
            self.pos += 1;
            if b == b'\\' {
                let esc = self.bytes[self.pos];
                self.pos += 1;
                s.push(esc as char);
            } else {
                s.push(b as char);
            }
        }
        self.pos += 1;
        s
    }

    fn parse_u64(&mut self) -> u64 {
        self.skip_ws();
        let start = self.pos;
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_digit() {
            self.pos += 1;
        }
        let s = std::str::from_utf8(&self.bytes[start..self.pos]).unwrap();
        s.parse::<u64>().unwrap()
    }

    fn parse_val(&mut self) -> JsonVal {
        match self.peek() {
            b'"' => JsonVal::Str(self.parse_str()),
            b'{' => {
                self.expect(b'{');
                let mut map = HashMap::new();
                if self.peek() != b'}' {
                    loop {
                        let k = self.parse_str();
                        self.expect(b':');
                        let v = self.parse_val();
                        map.insert(k, v);
                        if self.peek() == b',' {
                            self.pos += 1;
                        } else {
                            break;
                        }
                    }
                }
                self.expect(b'}');
                JsonVal::Obj(map)
            }
            b'[' => {
                self.expect(b'[');
                let mut arr = Vec::new();
                if self.peek() != b']' {
                    loop {
                        arr.push(self.parse_val());
                        if self.peek() == b',' {
                            self.pos += 1;
                        } else {
                            break;
                        }
                    }
                }
                self.expect(b']');
                JsonVal::Arr(arr)
            }
            b'0'..=b'9' => JsonVal::Num(self.parse_u64()),
            other => panic!("unexpected JSON byte {}", other as char),
        }
    }
}

fn parse_curves(arr: &[JsonVal]) -> Vec<CurveSpec> {
    arr.iter()
        .map(|v| {
            let c = CurveSpec {
                label: v.get("label").as_str().to_string(),
                bits: v.get("bits").as_u64() as u32,
                p: v.get("p").as_u64(),
                a: v.get("a").as_u64(),
                b: v.get("b").as_u64(),
                n_prime: v.get("n_prime").as_u64(),
                gx: v.get("gx").as_u64(),
                gy: v.get("gy").as_u64(),
            };
            c.verify_valid_prime_order();
            c
        })
        .collect()
}

// ============================================================================
// Panel Execution Structures
// ============================================================================

struct Panel1BitSummary {
    bits: u32,
    mean_log2_n: f64,
    lagrange_mean_ops: f64,
    rho_mean_ops: f64,
    speedup_rho_over_lagrange: f64,
}

struct Panel1Result {
    curves_count: usize,
    vss_trials: usize,
    feldman_honest_shares_checked: usize,
    feldman_honest_shares_passed: usize,
    feldman_corrupt_shares_checked: usize,
    feldman_corrupt_shares_rejected: usize,
    lagrange_reconstructed: usize,
    pedersen_honest_shares_checked: usize,
    pedersen_honest_shares_passed: usize,
    pedersen_trapdoor_forgeries: usize,
    pedersen_binding_extractions: usize,
    rho_trials: usize,
    rho_verified: usize,
    lagrange_ols_slope: f64,
    rho_ols_slope: f64,
    speedup_22b: f64,
    by_bits: Vec<Panel1BitSummary>,
}

struct Panel2BitSummary {
    bits: u32,
    mean_log2_n: f64,
    degdrop_mean_ops: f64,
    kangaroo_mean_ops: f64,
    rho_mean_ops: f64,
    kangaroo_speedup_vs_rho: f64,
}

struct Panel2Result {
    curves_count: usize,
    degdrop_trials: usize,
    degdrop_verified: usize,
    biased_trials: usize,
    biased_verified: usize,
    degdrop_ols_slope: f64,
    kangaroo_ols_slope: f64,
    rho_ols_slope: f64,
    kangaroo_22b_speedup_vs_rho: f64,
    by_bits: Vec<Panel2BitSummary>,
}

struct Panel3Result {
    curves_count: usize,
    transcripts_total: usize,
    simulator_exact_matches: usize,
    coeff_identity_exact_matches: usize,
    auc_tminus1_share_sum_lsb: f64,
    auc_tminus1_feldman_x_lsb: f64,
    auc_tminus1_sim_offset_lsb: f64,
    auc_tminus1_feldman_x_msb: f64,
    auc_t_share_control_lsb: f64,
    mi_raw_share_sum_lsb: f64,
    mi_bc_share_sum_lsb: f64,
    mi_raw_feldman_x_lsb: f64,
    mi_bc_feldman_x_lsb: f64,
    mi_raw_feldman_x_msb: f64,
    mi_bc_feldman_x_msb: f64,
    mi_raw_t_share_control_lsb: f64,
    mi_bc_t_share_control_lsb: f64,
    pedersen_zk_total: usize,
    pedersen_zk_exact: usize,
    additive_dkg_total: usize,
    additive_dkg_exact: usize,
    additive_dkg_auc_lsb: f64,
    additive_dkg_mi_bc_lsb: f64,
}

struct Panel4BitSummary {
    bits: u32,
    mean_log2_n: f64,
    lagrange_mean_ops: f64,
    kangaroo_mean_ops: f64,
    rho_bare_mean_ops: f64,
    rho_feldman_mean_ops: f64,
    feldman_over_bare_ratio: f64,
}

struct Panel4Result {
    curves_count: usize,
    targets_per_arm: usize,
    lagrange_verified: usize,
    kangaroo_verified: usize,
    rho_bare_verified: usize,
    rho_feldman_verified: usize,
    extrapolation_probes: usize,
    extrapolation_solves: usize,
    lagrange_ols_slope: f64,
    kangaroo_ols_slope: f64,
    rho_bare_ols_slope: f64,
    rho_feldman_ols_slope: f64,
    rho_bare_mean_s: f64,
    rho_feldman_mean_s: f64,
    feldman_over_bare_ratio: f64,
    welch_z_feldman_vs_bare: f64,
    by_bits: Vec<Panel4BitSummary>,
}

// ============================================================================
// Panel 1: Exact t-Share Shamir + Feldman & Pedersen VSS Positive Control A
// ============================================================================

fn run_panel1(
    curves: &[CurveSpec],
    thresholds: &[(usize, usize)],
    vss_trials: usize,
    rho_trials: usize,
    seed: u64,
) -> (Panel1Result, HashMap<u32, f64>) {
    let mut rng = SplitMix64::new(seed);
    let mut total_vss = 0usize;
    let mut feldman_honest_checked = 0usize;
    let mut feldman_honest_passed = 0usize;
    let mut feldman_corrupt_checked = 0usize;
    let mut feldman_corrupt_rejected = 0usize;
    let mut lagrange_rec = 0usize;
    let mut pedersen_honest_checked = 0usize;
    let mut pedersen_honest_passed = 0usize;
    let mut pedersen_forgeries = 0usize;
    let mut pedersen_bindings = 0usize;
    let mut rho_total = 0usize;
    let mut rho_ok = 0usize;

    let mut lag_ops_by_bits: HashMap<u32, Vec<f64>> = HashMap::new();
    let mut rho_ops_by_bits: HashMap<u32, Vec<f64>> = HashMap::new();
    let mut log2n_by_bits: HashMap<u32, Vec<f64>> = HashMap::new();

    for curve in curves {
        let g = curve.generator();
        let n = curve.n_prime;
        log2n_by_bits
            .entry(curve.bits)
            .or_default()
            .push((n as f64).log2());

        for &(t, num_shares) in thresholds {
            for _ in 0..vss_trials {
                total_vss += 1;
                let secret_k = rng.nonzero_mod(n);
                let mut f_coeffs = vec![secret_k];
                for j in 1..t {
                    let c = if j == t - 1 {
                        rng.nonzero_mod(n)
                    } else {
                        rng.range_u64(n)
                    };
                    f_coeffs.push(c);
                }

                // Feldman commitments C_j = [a_j]G
                let commits: Vec<Point> = f_coeffs.iter().map(|&c| curve.mul(c, g)).collect();
                let q = commits[0];

                // Deal shares and verify Feldman VSS (honest + corrupted)
                let mut shares = Vec::with_capacity(num_shares);
                for idx in 1..=num_shares {
                    let x = idx as u64;
                    let y = eval_poly_mod(&f_coeffs, x, n);
                    shares.push((x, y));

                    let lhs = curve.mul(y, g);
                    let rhs = eval_commitment_poly(curve, &commits, x);
                    feldman_honest_checked += 1;
                    if lhs == rhs {
                        feldman_honest_passed += 1;
                    }
                }

                // Corrupted share rejection check on share 1
                let bad_y = add_mod(shares[0].1, 1, n);
                feldman_corrupt_checked += 1;
                if curve.mul(bad_y, g) != eval_commitment_poly(curve, &commits, 1) {
                    feldman_corrupt_rejected += 1;
                }

                // Exact O(t^2) Lagrange reconstruction from a t-subset
                let subset = &shares[..t];
                let (k_rec, ops) = lagrange_at_zero(subset, n);
                if k_rec == secret_k && curve.mul(k_rec, g) == q {
                    lagrange_rec += 1;
                }
                lag_ops_by_bits
                    .entry(curve.bits)
                    .or_default()
                    .push(ops as f64);

                // Pedersen VSS: H = [s]G, D_j = [a_j]G + [b_j]H
                let trapdoor_s = 2 + rng.range_u64(n - 2);
                let h_pt = curve.mul(trapdoor_s, g);
                let mut g_coeffs = Vec::with_capacity(t);
                for _ in 0..t {
                    g_coeffs.push(rng.nonzero_mod(n));
                }
                let d_commits: Vec<Point> = f_coeffs
                    .iter()
                    .zip(g_coeffs.iter())
                    .map(|(&aj, &bj)| curve.add(curve.mul(aj, g), curve.mul(bj, h_pt)))
                    .collect();

                for idx in 1..=num_shares {
                    let x = idx as u64;
                    let fi = eval_poly_mod(&f_coeffs, x, n);
                    let gi = eval_poly_mod(&g_coeffs, x, n);
                    let lhs = curve.add(curve.mul(fi, g), curve.mul(gi, h_pt));
                    let rhs = eval_commitment_poly(curve, &d_commits, x);
                    pedersen_honest_checked += 1;
                    if lhs == rhs {
                        pedersen_honest_passed += 1;
                    }
                }

                // Trapdoor equivocation (forging arbitrary k' != k in O(1))
                let k_forged = add_mod(secret_k, 1 + rng.range_u64(n - 2), n);
                let r0 = g_coeffs[0];
                let r0_forged = add_mod(
                    r0,
                    mul_mod(sub_mod(secret_k, k_forged, n), inv_mod(trapdoor_s, n), n),
                    n,
                );
                let forged_commit =
                    curve.add(curve.mul(k_forged, g), curve.mul(r0_forged, h_pt));
                if forged_commit == d_commits[0] && k_forged != secret_k {
                    pedersen_forgeries += 1;
                }

                // Discrete-log binding extraction from the two distinct openings
                let dr = sub_mod(r0, r0_forged, n);
                if dr != 0 {
                    let s_rec = mul_mod(sub_mod(k_forged, secret_k, n), inv_mod(dr, n), n);
                    if s_rec == trapdoor_s && curve.mul(s_rec, g) == h_pt {
                        pedersen_bindings += 1;
                    }
                }
            }
        }

        // Matched W=16 Pollard rho baseline on the exact same 24 curves
        for _ in 0..rho_trials {
            rho_total += 1;
            let k = rng.nonzero_mod(n);
            let q = curve.mul(k, g);
            let out = pollard_rho_w16_plain(curve, q, &mut rng);
            if out.verified && out.recovered == k {
                rho_ok += 1;
            }
            rho_ops_by_bits
                .entry(curve.bits)
                .or_default()
                .push(out.group_ops as f64);
        }
    }

    let mut bit_keys: Vec<u32> = log2n_by_bits.keys().copied().collect();
    bit_keys.sort_unstable();

    let mut xs = Vec::new();
    let mut ys_lag = Vec::new();
    let mut ys_rho = Vec::new();
    let mut by_bits = Vec::new();
    let mut rho_mean_map = HashMap::new();

    for b in bit_keys {
        let ln_vals = &log2n_by_bits[&b];
        let lag_vals = &lag_ops_by_bits[&b];
        let rho_vals = &rho_ops_by_bits[&b];
        let mean_ln = ln_vals.iter().sum::<f64>() / ln_vals.len() as f64;
        let mean_lag = lag_vals.iter().sum::<f64>() / lag_vals.len() as f64;
        let mean_rho = rho_vals.iter().sum::<f64>() / rho_vals.len() as f64;
        xs.push(mean_ln);
        ys_lag.push(mean_lag.log2());
        ys_rho.push(mean_rho.log2());
        rho_mean_map.insert(b, mean_rho);
        by_bits.push(Panel1BitSummary {
            bits: b,
            mean_log2_n: mean_ln,
            lagrange_mean_ops: mean_lag,
            rho_mean_ops: mean_rho,
            speedup_rho_over_lagrange: mean_rho / mean_lag,
        });
    }

    let speedup_22b = by_bits
        .iter()
        .find(|s| s.bits == 22)
        .map_or(0.0, |s| s.speedup_rho_over_lagrange);

    (
        Panel1Result {
            curves_count: curves.len(),
            vss_trials: total_vss,
            feldman_honest_shares_checked: feldman_honest_checked,
            feldman_honest_shares_passed: feldman_honest_passed,
            feldman_corrupt_shares_checked: feldman_corrupt_checked,
            feldman_corrupt_shares_rejected: feldman_corrupt_rejected,
            lagrange_reconstructed: lagrange_rec,
            pedersen_honest_shares_checked: pedersen_honest_checked,
            pedersen_honest_shares_passed: pedersen_honest_passed,
            pedersen_trapdoor_forgeries: pedersen_forgeries,
            pedersen_binding_extractions: pedersen_bindings,
            rho_trials: rho_total,
            rho_verified: rho_ok,
            lagrange_ols_slope: ols_slope(&xs, &ys_lag),
            rho_ols_slope: ols_slope(&xs, &ys_rho),
            speedup_22b,
            by_bits,
        },
        rho_mean_map,
    )
}

// ============================================================================
// Panel 2: Active Fault / Degree-Drop / Biased Top-Coefficient Collapse
// ============================================================================

fn run_panel2(
    curves: &[CurveSpec],
    trials_per_curve: usize,
    degdrop_thresholds: &[usize],
    biased_t: usize,
    rho_mean_by_bits: &HashMap<u32, f64>,
    seed: u64,
) -> Panel2Result {
    let mut rng = SplitMix64::new(seed);
    let mut degdrop_trials = 0usize;
    let mut degdrop_verified = 0usize;
    let mut biased_trials = 0usize;
    let mut biased_verified = 0usize;

    let mut dd_ops_by_bits: HashMap<u32, Vec<f64>> = HashMap::new();
    let mut kang_ops_by_bits: HashMap<u32, Vec<f64>> = HashMap::new();
    let mut log2n_by_bits: HashMap<u32, Vec<f64>> = HashMap::new();

    for curve in curves {
        let g = curve.generator();
        let n = curve.n_prime;
        let window = isqrt_u64(n);
        log2n_by_bits
            .entry(curve.bits)
            .or_default()
            .push((n as f64).log2());

        for trial in 0..trials_per_curve {
            // 2A: Dealer Degree-Drop Fault (a_{t-1} = 0, C_{t-1} = O)
            let t_dd = degdrop_thresholds[trial % degdrop_thresholds.len()];
            let secret_k = rng.nonzero_mod(n);
            let mut coeffs = vec![secret_k];
            for j in 1..t_dd {
                if j == t_dd - 1 {
                    coeffs.push(0); // degree-drop fault!
                } else {
                    coeffs.push(rng.nonzero_mod(n));
                }
            }
            let q = curve.mul(secret_k, g);
            // Adversary holds ONLY t - 1 shares
            let shares: Vec<(u64, u64)> = (1..t_dd)
                .map(|i| {
                    let x = i as u64;
                    (x, eval_poly_mod(&coeffs, x, n))
                })
                .collect();
            let (k_rec, ops) = lagrange_at_zero(&shares, n);
            degdrop_trials += 1;
            if k_rec == secret_k && curve.mul(k_rec, g) == q {
                degdrop_verified += 1;
            }
            dd_ops_by_bits
                .entry(curve.bits)
                .or_default()
                .push(ops as f64);

            // 2B: Biased Top-Coefficient / Small-Window Mask (0 <= a_{t-1} < floor(sqrt(N)))
            let secret_k2 = rng.nonzero_mod(n);
            let a_top = rng.range_u64(window);
            let mut b_coeffs = vec![secret_k2];
            for _ in 1..(biased_t - 1) {
                b_coeffs.push(rng.range_u64(n));
            }
            b_coeffs.push(a_top);
            let q2 = curve.mul(secret_k2, g);
            // Adversary holds t - 1 shares {(x_r, y_r)} and Q2
            let shares2: Vec<(u64, u64)> = (1..biased_t)
                .map(|i| {
                    let x = i as u64;
                    (x, eval_poly_mod(&b_coeffs, x, n))
                })
                .collect();
            // Exact 1-DOF affine reduction:
            // f(x) = p_{t-2}(x) + a_{t-1} * prod_{r=1}^{t-1} (x - x_r)
            // k = f(0) = k_0 + c * a_{t-1} mod N, where c = prod (-x_r) mod N
            let (k0, _) = lagrange_at_zero(&shares2, n);
            let mut c_fac = 1u64;
            for &(xr, _) in &shares2 {
                c_fac = mul_mod(c_fac, n - xr, n);
            }
            let base_g_prime = curve.mul(c_fac, g);
            let target_q_prime = curve.sub(q2, curve.mul(k0, g));
            let kang = pollard_kangaroo(curve, base_g_prime, target_q_prime, window, &mut rng);
            let k_rec2 = add_mod(k0, mul_mod(c_fac, kang.recovered, n), n);
            biased_trials += 1;
            if kang.verified && k_rec2 == secret_k2 && curve.mul(k_rec2, g) == q2 {
                biased_verified += 1;
            }
            kang_ops_by_bits
                .entry(curve.bits)
                .or_default()
                .push(kang.group_ops as f64);
        }
    }

    let mut bit_keys: Vec<u32> = log2n_by_bits.keys().copied().collect();
    bit_keys.sort_unstable();

    let mut xs = Vec::new();
    let mut ys_dd = Vec::new();
    let mut ys_kang = Vec::new();
    let mut ys_rho = Vec::new();
    let mut by_bits = Vec::new();

    for b in bit_keys {
        let mean_ln = log2n_by_bits[&b].iter().sum::<f64>() / log2n_by_bits[&b].len() as f64;
        let mean_dd = dd_ops_by_bits[&b].iter().sum::<f64>() / dd_ops_by_bits[&b].len() as f64;
        let mean_kang =
            kang_ops_by_bits[&b].iter().sum::<f64>() / kang_ops_by_bits[&b].len() as f64;
        let mean_rho = rho_mean_by_bits[&b];
        xs.push(mean_ln);
        ys_dd.push(mean_dd.log2());
        ys_kang.push(mean_kang.log2());
        ys_rho.push(mean_rho.log2());
        by_bits.push(Panel2BitSummary {
            bits: b,
            mean_log2_n: mean_ln,
            degdrop_mean_ops: mean_dd,
            kangaroo_mean_ops: mean_kang,
            rho_mean_ops: mean_rho,
            kangaroo_speedup_vs_rho: mean_rho / mean_kang,
        });
    }

    let kang_22b_speedup = by_bits
        .iter()
        .find(|s| s.bits == 22)
        .map_or(0.0, |s| s.kangaroo_speedup_vs_rho);

    Panel2Result {
        curves_count: curves.len(),
        degdrop_trials,
        degdrop_verified,
        biased_trials,
        biased_verified,
        degdrop_ols_slope: ols_slope(&xs, &ys_dd),
        kangaroo_ols_slope: ols_slope(&xs, &ys_kang),
        rho_ols_slope: ols_slope(&xs, &ys_rho),
        kangaroo_22b_speedup_vs_rho: kang_22b_speedup,
        by_bits,
    }
}

// ============================================================================
// Panel 3: Cold (t-1)-Share + Full Feldman Simulator Wall & Zero-Leakage Audit
// ============================================================================

struct Panel3Config<'a> {
    curves: &'a [CurveSpec],
    thresholds: &'a [(usize, usize)],
    transcripts_per_curve: usize,
    pedersen_zk_per_curve: usize,
    dkg_m_values: &'a [usize],
    dkg_per_curve_m: usize,
    mi_bins: usize,
    seed: u64,
}

fn run_panel3(cfg: &Panel3Config<'_>) -> Panel3Result {
    let curves = cfg.curves;
    let thresholds = cfg.thresholds;
    let transcripts_per_curve = cfg.transcripts_per_curve;
    let pedersen_zk_per_curve = cfg.pedersen_zk_per_curve;
    let dkg_m_values = cfg.dkg_m_values;
    let dkg_per_curve_m = cfg.dkg_per_curve_m;
    let mi_bins = cfg.mi_bins;
    let mut rng = SplitMix64::new(cfg.seed);
    let total_expected = curves.len() * transcripts_per_curve;

    let mut simulator_exact = 0usize;
    let mut coeff_exact = 0usize;

    let mut scores_share_sum = Vec::with_capacity(total_expected);
    let mut scores_feldman_x = Vec::with_capacity(total_expected);
    let mut scores_sim_offset = Vec::with_capacity(total_expected);
    let mut scores_t_share_ctrl = Vec::with_capacity(total_expected);
    let mut labels_lsb = Vec::with_capacity(total_expected);
    let mut labels_msb = Vec::with_capacity(total_expected);

    let mut bins_share_sum = Vec::with_capacity(total_expected);
    let mut bins_feldman_x = Vec::with_capacity(total_expected);
    let mut bins_t_ctrl = Vec::with_capacity(total_expected);
    let mut bins_lsb = Vec::with_capacity(total_expected);
    let mut bins_msb = Vec::with_capacity(total_expected);

    let mut pedersen_zk_total = 0usize;
    let mut pedersen_zk_exact = 0usize;

    let mut dkg_total = 0usize;
    let mut dkg_exact = 0usize;
    let mut dkg_scores = Vec::new();
    let mut dkg_labels_lsb = Vec::new();
    let mut dkg_bins_feat = Vec::new();
    let mut dkg_bins_lsb = Vec::new();

    for curve in curves {
        let g = curve.generator();
        let n = curve.n_prime;
        let p = curve.p;

        // Precompute simulator basis L_0(x) for each threshold t using fixed evaluation points 1..t
        let basis_by_t: Vec<(usize, Vec<u64>)> = thresholds
            .iter()
            .map(|&(t, _)| {
                let dummy: Vec<(u64, u64)> = (1..t).map(|i| (i as u64, 0u64)).collect();
                let (_, l0) = build_tminus1_simulator_polys(&dummy, n);
                (t, l0)
            })
            .collect();

        // 3A & 3B: 1,000 cold transcripts per curve across the 4 thresholds
        for idx in 0..transcripts_per_curve {
            let (t, ref l0) = basis_by_t[idx % basis_by_t.len()];
            let secret_k = rng.nonzero_mod(n);
            let mut f_coeffs = Vec::with_capacity(t);
            f_coeffs.push(secret_k);
            for j in 1..t {
                let c = if j == t - 1 {
                    rng.nonzero_mod(n)
                } else {
                    rng.range_u64(n)
                };
                f_coeffs.push(c);
            }

            // Honest dealer Feldman commitments C_j = [a_j]G
            let commits: Vec<Point> = f_coeffs.iter().map(|&c| curve.mul(c, g)).collect();
            let q = commits[0];

            // t - 1 shares at x = 1..t-1 (plus t-th share at x = t for positive control)
            let mut tminus1_shares = Vec::with_capacity(t - 1);
            let mut share_sum = 0u64;
            for r in 1..t {
                let x = r as u64;
                let y = eval_poly_mod(&f_coeffs, x, n);
                tminus1_shares.push((x, y));
                share_sum = add_mod(share_sum, y, n);
            }
            let y_t = eval_poly_mod(&f_coeffs, t as u64, n);

            // Black-box Simulator (given ONLY G, Q, and t - 1 shares)
            let mut pts_f0 = Vec::with_capacity(t);
            pts_f0.push((0u64, 0u64));
            pts_f0.extend_from_slice(&tminus1_shares);
            let f0 = lagrange_interpolate_poly(&pts_f0, n);

            let mut all_commits_ok = true;
            let mut all_coeffs_ok = true;
            for j in 0..t {
                let expected_c = curve.add(curve.mul(f0[j], g), curve.mul(l0[j], q));
                if expected_c != commits[j] {
                    all_commits_ok = false;
                }
                let expected_a = add_mod(f0[j], mul_mod(secret_k, l0[j], n), n);
                if expected_a != f_coeffs[j] {
                    all_coeffs_ok = false;
                }
            }
            if all_commits_ok {
                simulator_exact += 1;
            }
            if all_coeffs_ok {
                coeff_exact += 1;
            }

            // Aggregate Feldman C_1..C_{t-1} x-coordinates
            let mut feldman_x_sum = 0u64;
            for c in commits.iter().skip(1) {
                feldman_x_sum = add_mod(feldman_x_sum, c.x, p);
            }

            // Positive control: full t-share Lagrange parity
            let mut all_t_shares = tminus1_shares.clone();
            all_t_shares.push((t as u64, y_t));
            let (k_ctrl, _) = lagrange_at_zero(&all_t_shares, n);
            let lsb = (secret_k & 1) as u8;
            let msb = u8::from(secret_k >= n / 2);

            let norm_share = (share_sum as f64) / (n as f64);
            let norm_fx = (feldman_x_sum as f64) / (p as f64);
            let norm_off = (f0[1] as f64) / (n as f64);

            scores_share_sum.push(norm_share);
            scores_feldman_x.push(norm_fx);
            scores_sim_offset.push(norm_off);
            scores_t_share_ctrl.push((k_ctrl & 1) as f64);
            labels_lsb.push(lsb);
            labels_msb.push(msb);

            bins_share_sum.push(((norm_share * mi_bins as f64) as usize).min(mi_bins - 1));
            bins_feldman_x.push(((norm_fx * mi_bins as f64) as usize).min(mi_bins - 1));
            bins_t_ctrl.push((k_ctrl & 1) as usize);
            bins_lsb.push(lsb as usize);
            bins_msb.push(msb as usize);
        }

        // 3C-1: Zero-Knowledge Pedersen Simulator Verification
        for idx in 0..pedersen_zk_per_curve {
            let (t, ref l0) = basis_by_t[idx % basis_by_t.len()];
            let s_trap = 2 + rng.range_u64(n - 2);
            let h_pt = curve.mul(s_trap, g);
            let k_sec = rng.nonzero_mod(n);
            let mut f_c = vec![k_sec];
            let mut g_c = vec![rng.nonzero_mod(n)];
            for _ in 1..t {
                f_c.push(rng.nonzero_mod(n));
                g_c.push(rng.nonzero_mod(n));
            }
            let d_commits: Vec<Point> = f_c
                .iter()
                .zip(g_c.iter())
                .map(|(&aj, &bj)| curve.add(curve.mul(aj, g), curve.mul(bj, h_pt)))
                .collect();
            let d0 = d_commits[0];

            let mut f_pts = vec![(0u64, 0u64)];
            let mut g_pts = vec![(0u64, 0u64)];
            for r in 1..t {
                let x = r as u64;
                f_pts.push((x, eval_poly_mod(&f_c, x, n)));
                g_pts.push((x, eval_poly_mod(&g_c, x, n)));
            }
            let f0 = lagrange_interpolate_poly(&f_pts, n);
            let g0 = lagrange_interpolate_poly(&g_pts, n);

            let mut ok = true;
            for j in 0..t {
                let sim_d = curve.add(
                    curve.add(curve.mul(f0[j], g), curve.mul(g0[j], h_pt)),
                    curve.mul(l0[j], d0),
                );
                if sim_d != d_commits[j] {
                    ok = false;
                }
            }
            pedersen_zk_total += 1;
            if ok {
                pedersen_zk_exact += 1;
            }
        }

        // 3C-2: m-of-m Additive DKG Split Collapse
        for &m in dkg_m_values {
            for _ in 0..dkg_per_curve_m {
                let mut shares_k = Vec::with_capacity(m);
                let mut sum_k = 0u64;
                let mut sum_q = Point::INFINITY;
                for _ in 0..m {
                    let kr = rng.nonzero_mod(n);
                    shares_k.push(kr);
                    sum_k = add_mod(sum_k, kr, n);
                    sum_q = curve.add(sum_q, curve.mul(kr, g));
                }
                if sum_k == 0 {
                    continue;
                }
                // Reveal m - 1 shares k_1..k_{m-1}
                let mut revealed_sum = 0u64;
                let mut revealed_q = Point::INFINITY;
                for &kr in &shares_k[..m - 1] {
                    revealed_sum = add_mod(revealed_sum, kr, n);
                    revealed_q = curve.add(revealed_q, curve.mul(kr, g));
                }
                let q_m_derived = curve.sub(sum_q, revealed_q);
                let q_m_true = curve.mul(shares_k[m - 1], g);
                dkg_total += 1;
                if q_m_derived == q_m_true {
                    dkg_exact += 1;
                }
                let norm_rev = (revealed_sum as f64) / (n as f64);
                let lsb = (sum_k & 1) as u8;
                dkg_scores.push(norm_rev);
                dkg_labels_lsb.push(lsb);
                dkg_bins_feat.push(((norm_rev * mi_bins as f64) as usize).min(mi_bins - 1));
                dkg_bins_lsb.push(lsb as usize);
            }
        }
    }

    let (mi_raw_sh, mi_bc_sh, _) = mutual_info_bc(&bins_share_sum, &bins_lsb, mi_bins, 2);
    let (mi_raw_fx, mi_bc_fx, _) = mutual_info_bc(&bins_feldman_x, &bins_lsb, mi_bins, 2);
    let (mi_raw_fxm, mi_bc_fxm, _) = mutual_info_bc(&bins_feldman_x, &bins_msb, mi_bins, 2);
    let (mi_raw_ctrl, mi_bc_ctrl, _) = mutual_info_bc(&bins_t_ctrl, &bins_lsb, 2, 2);
    let (_, dkg_mi_bc, _) = mutual_info_bc(&dkg_bins_feat, &dkg_bins_lsb, mi_bins, 2);

    Panel3Result {
        curves_count: curves.len(),
        transcripts_total: total_expected,
        simulator_exact_matches: simulator_exact,
        coeff_identity_exact_matches: coeff_exact,
        auc_tminus1_share_sum_lsb: roc_auc(&scores_share_sum, &labels_lsb),
        auc_tminus1_feldman_x_lsb: roc_auc(&scores_feldman_x, &labels_lsb),
        auc_tminus1_sim_offset_lsb: roc_auc(&scores_sim_offset, &labels_lsb),
        auc_tminus1_feldman_x_msb: roc_auc(&scores_feldman_x, &labels_msb),
        auc_t_share_control_lsb: roc_auc(&scores_t_share_ctrl, &labels_lsb),
        mi_raw_share_sum_lsb: mi_raw_sh,
        mi_bc_share_sum_lsb: mi_bc_sh,
        mi_raw_feldman_x_lsb: mi_raw_fx,
        mi_bc_feldman_x_lsb: mi_bc_fx,
        mi_raw_feldman_x_msb: mi_raw_fxm,
        mi_bc_feldman_x_msb: mi_bc_fxm,
        mi_raw_t_share_control_lsb: mi_raw_ctrl,
        mi_bc_t_share_control_lsb: mi_bc_ctrl,
        pedersen_zk_total,
        pedersen_zk_exact,
        additive_dkg_total: dkg_total,
        additive_dkg_exact: dkg_exact,
        additive_dkg_auc_lsb: roc_auc(&dkg_scores, &dkg_labels_lsb),
        additive_dkg_mi_bc_lsb: dkg_mi_bc,
    }
}

// ============================================================================
// Panel 4: End-to-End Live 5-Arm Benchmarks (28 Cold Prime-Order Curves 12b..18b)
// ============================================================================

fn run_panel4(
    curves: &[CurveSpec],
    targets_per_curve: usize,
    threshold_t: usize,
    seed: u64,
) -> Panel4Result {
    let mut rng = SplitMix64::new(seed);
    let mut lagrange_verified = 0usize;
    let mut kangaroo_verified = 0usize;
    let mut rho_bare_verified = 0usize;
    let mut rho_feldman_verified = 0usize;
    let mut extrap_probes = 0usize;
    let mut extrap_solves = 0usize;

    let mut lag_by_bits: HashMap<u32, Vec<f64>> = HashMap::new();
    let mut kang_by_bits: HashMap<u32, Vec<f64>> = HashMap::new();
    let mut bare_by_bits: HashMap<u32, Vec<f64>> = HashMap::new();
    let mut feld_by_bits: HashMap<u32, Vec<f64>> = HashMap::new();
    let mut log2n_by_bits: HashMap<u32, Vec<f64>> = HashMap::new();

    let mut bare_s_all = Vec::new();
    let mut feld_s_all = Vec::new();

    for curve in curves {
        let g = curve.generator();
        let n = curve.n_prime;
        let sqrt_n = (n as f64).sqrt();
        let window = isqrt_u64(n);
        log2n_by_bits
            .entry(curve.bits)
            .or_default()
            .push((n as f64).log2());

        for trial in 0..targets_per_curve {
            let secret_k = rng.nonzero_mod(n);
            let mut f_coeffs = vec![secret_k];
            for j in 1..threshold_t {
                let c = if j == threshold_t - 1 {
                    rng.nonzero_mod(n)
                } else {
                    rng.range_u64(n)
                };
                f_coeffs.push(c);
            }
            let commits: Vec<Point> = f_coeffs.iter().map(|&c| curve.mul(c, g)).collect();
            let q = commits[0];

            let all_t_shares: Vec<(u64, u64)> = (1..=threshold_t)
                .map(|i| (i as u64, eval_poly_mod(&f_coeffs, i as u64, n)))
                .collect();
            let tminus1_shares = &all_t_shares[..threshold_t - 1];

            // Arm 1: shamir_t_share_lagrange_o1
            let (k_lag, lag_ops) = lagrange_at_zero(&all_t_shares, n);
            if k_lag == secret_k && curve.mul(k_lag, g) == q {
                lagrange_verified += 1;
            }
            lag_by_bits
                .entry(curve.bits)
                .or_default()
                .push(lag_ops as f64);

            // Arm 2: biased_top_coeff_tminus1_kangaroo (a_{t-1} < floor(sqrt(N)))
            let a_top = rng.range_u64(window);
            let mut biased_coeffs = vec![secret_k];
            for _ in 1..(threshold_t - 1) {
                biased_coeffs.push(rng.range_u64(n));
            }
            biased_coeffs.push(a_top);
            let biased_shares: Vec<(u64, u64)> = (1..threshold_t)
                .map(|i| (i as u64, eval_poly_mod(&biased_coeffs, i as u64, n)))
                .collect();
            let (k0, _) = lagrange_at_zero(&biased_shares, n);
            let mut c_fac = 1u64;
            for &(xr, _) in &biased_shares {
                c_fac = mul_mod(c_fac, n - xr, n);
            }
            let kang = pollard_kangaroo(
                curve,
                curve.mul(c_fac, g),
                curve.sub(q, curve.mul(k0, g)),
                window,
                &mut rng,
            );
            let k_kang = add_mod(k0, mul_mod(c_fac, kang.recovered, n), n);
            if kang.verified && k_kang == secret_k && curve.mul(k_kang, g) == q {
                kangaroo_verified += 1;
            }
            kang_by_bits
                .entry(curve.bits)
                .or_default()
                .push(kang.group_ops as f64);

            // Arm 3: cold_ec_pollard_rho_w16_neg (bare (G, Q))
            let bare = pollard_rho_w16_neg_bare(curve, q, &mut rng);
            if bare.verified && bare.recovered == secret_k {
                rho_bare_verified += 1;
            }
            bare_by_bits
                .entry(curve.bits)
                .or_default()
                .push(bare.group_ops as f64);
            bare_s_all.push(bare.group_ops as f64 / sqrt_n);

            // Arm 4: cold_tminus1_feldman_augmented_rho (C_0..C_{t-1} mixed into W=16 table)
            let feld =
                pollard_rho_w16_neg_feldman(curve, q, &commits, tminus1_shares, &mut rng);
            if feld.verified && feld.recovered == secret_k {
                rho_feldman_verified += 1;
            }
            feld_by_bits
                .entry(curve.bits)
                .or_default()
                .push(feld.group_ops as f64);
            feld_s_all.push(feld.group_ops as f64 / sqrt_n);

            // Arm 5: cold_tminus1_lagrange_extrapolation_probe (1 probe per curve)
            if trial == 0 {
                extrap_probes += 1;
                let (k_guess, _) = lagrange_at_zero(tminus1_shares, n);
                if curve.mul(k_guess, g) == q {
                    extrap_solves += 1;
                }
            }
        }
    }

    let mut bit_keys: Vec<u32> = log2n_by_bits.keys().copied().collect();
    bit_keys.sort_unstable();

    let mut xs = Vec::new();
    let mut ys_lag = Vec::new();
    let mut ys_kang = Vec::new();
    let mut ys_bare = Vec::new();
    let mut ys_feld = Vec::new();
    let mut by_bits = Vec::new();

    for b in bit_keys {
        let mean_ln = log2n_by_bits[&b].iter().sum::<f64>() / log2n_by_bits[&b].len() as f64;
        let m_lag = lag_by_bits[&b].iter().sum::<f64>() / lag_by_bits[&b].len() as f64;
        let m_kang = kang_by_bits[&b].iter().sum::<f64>() / kang_by_bits[&b].len() as f64;
        let m_bare = bare_by_bits[&b].iter().sum::<f64>() / bare_by_bits[&b].len() as f64;
        let m_feld = feld_by_bits[&b].iter().sum::<f64>() / feld_by_bits[&b].len() as f64;
        xs.push(mean_ln);
        ys_lag.push(m_lag.log2());
        ys_kang.push(m_kang.log2());
        ys_bare.push(m_bare.log2());
        ys_feld.push(m_feld.log2());
        by_bits.push(Panel4BitSummary {
            bits: b,
            mean_log2_n: mean_ln,
            lagrange_mean_ops: m_lag,
            kangaroo_mean_ops: m_kang,
            rho_bare_mean_ops: m_bare,
            rho_feldman_mean_ops: m_feld,
            feldman_over_bare_ratio: m_feld / m_bare,
        });
    }

    let mean_bare_s = bare_s_all.iter().sum::<f64>() / bare_s_all.len() as f64;
    let mean_feld_s = feld_s_all.iter().sum::<f64>() / feld_s_all.len() as f64;

    Panel4Result {
        curves_count: curves.len(),
        targets_per_arm: curves.len() * targets_per_curve,
        lagrange_verified,
        kangaroo_verified,
        rho_bare_verified,
        rho_feldman_verified,
        extrapolation_probes: extrap_probes,
        extrapolation_solves: extrap_solves,
        lagrange_ols_slope: ols_slope(&xs, &ys_lag),
        kangaroo_ols_slope: ols_slope(&xs, &ys_kang),
        rho_bare_ols_slope: ols_slope(&xs, &ys_bare),
        rho_feldman_ols_slope: ols_slope(&xs, &ys_feld),
        rho_bare_mean_s: mean_bare_s,
        rho_feldman_mean_s: mean_feld_s,
        feldman_over_bare_ratio: mean_feld_s / mean_bare_s,
        welch_z_feldman_vs_bare: welch_z(&feld_s_all, &bare_s_all),
        by_bits,
    }
}

// ============================================================================
// JSON Output Serialization (Zero External Dependencies)
// ============================================================================

fn format_measurements_json(
    elapsed_s: f64,
    p1: &Panel1Result,
    p2: &Panel2Result,
    p3: &Panel3Result,
    p4: &Panel4Result,
    falsifier_triggered: bool,
) -> String {
    let mut out = String::with_capacity(8192);
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"PRIME-MULTIPARTY-THRESHOLD-SHAMIR-LAGRANGE-DKG-VS-COLD-EC-20261225\",\n");
    out.push_str("  \"expspec_id\": \"EXP-PTHS-001\",\n");
    out.push_str("  \"wave\": \"91A\",\n");
    out.push_str(&format!("  \"elapsed_s\": {elapsed_s:.6},\n"));
    out.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));

    // Panel 1
    out.push_str("  \"panel1\": {\n");
    out.push_str(&format!("    \"curves_count\": {},\n", p1.curves_count));
    out.push_str(&format!("    \"vss_trials\": {},\n", p1.vss_trials));
    out.push_str(&format!("    \"feldman_honest_shares_checked\": {},\n", p1.feldman_honest_shares_checked));
    out.push_str(&format!("    \"feldman_honest_shares_passed\": {},\n", p1.feldman_honest_shares_passed));
    out.push_str(&format!("    \"feldman_corrupt_shares_checked\": {},\n", p1.feldman_corrupt_shares_checked));
    out.push_str(&format!("    \"feldman_corrupt_shares_rejected\": {},\n", p1.feldman_corrupt_shares_rejected));
    out.push_str(&format!("    \"lagrange_reconstructed\": {},\n", p1.lagrange_reconstructed));
    out.push_str(&format!("    \"pedersen_honest_shares_checked\": {},\n", p1.pedersen_honest_shares_checked));
    out.push_str(&format!("    \"pedersen_honest_shares_passed\": {},\n", p1.pedersen_honest_shares_passed));
    out.push_str(&format!("    \"pedersen_trapdoor_forgeries\": {},\n", p1.pedersen_trapdoor_forgeries));
    out.push_str(&format!("    \"pedersen_binding_extractions\": {},\n", p1.pedersen_binding_extractions));
    out.push_str(&format!("    \"rho_trials\": {},\n", p1.rho_trials));
    out.push_str(&format!("    \"rho_verified\": {},\n", p1.rho_verified));
    out.push_str(&format!("    \"lagrange_ols_slope\": {:.6},\n", p1.lagrange_ols_slope));
    out.push_str(&format!("    \"rho_ols_slope\": {:.6},\n", p1.rho_ols_slope));
    out.push_str(&format!("    \"speedup_22b\": {:.4},\n", p1.speedup_22b));
    out.push_str("    \"by_bits\": [\n");
    for (i, row) in p1.by_bits.iter().enumerate() {
        let comma = if i + 1 < p1.by_bits.len() { "," } else { "" };
        out.push_str(&format!(
            "      {{\"bits\": {}, \"mean_log2_n\": {:.4}, \"lagrange_mean_ops\": {:.4}, \"rho_mean_ops\": {:.4}, \"speedup_rho_over_lagrange\": {:.4}}}{comma}\n",
            row.bits, row.mean_log2_n, row.lagrange_mean_ops, row.rho_mean_ops, row.speedup_rho_over_lagrange
        ));
    }
    out.push_str("    ]\n");
    out.push_str("  },\n");

    // Panel 2
    out.push_str("  \"panel2\": {\n");
    out.push_str(&format!("    \"curves_count\": {},\n", p2.curves_count));
    out.push_str(&format!("    \"degdrop_trials\": {},\n", p2.degdrop_trials));
    out.push_str(&format!("    \"degdrop_verified\": {},\n", p2.degdrop_verified));
    out.push_str(&format!("    \"biased_trials\": {},\n", p2.biased_trials));
    out.push_str(&format!("    \"biased_verified\": {},\n", p2.biased_verified));
    out.push_str(&format!("    \"degdrop_ols_slope\": {:.6},\n", p2.degdrop_ols_slope));
    out.push_str(&format!("    \"kangaroo_ols_slope\": {:.6},\n", p2.kangaroo_ols_slope));
    out.push_str(&format!("    \"rho_ols_slope\": {:.6},\n", p2.rho_ols_slope));
    out.push_str(&format!("    \"kangaroo_22b_speedup_vs_rho\": {:.4},\n", p2.kangaroo_22b_speedup_vs_rho));
    out.push_str("    \"by_bits\": [\n");
    for (i, row) in p2.by_bits.iter().enumerate() {
        let comma = if i + 1 < p2.by_bits.len() { "," } else { "" };
        out.push_str(&format!(
            "      {{\"bits\": {}, \"mean_log2_n\": {:.4}, \"degdrop_mean_ops\": {:.4}, \"kangaroo_mean_ops\": {:.4}, \"rho_mean_ops\": {:.4}, \"kangaroo_speedup_vs_rho\": {:.4}}}{comma}\n",
            row.bits, row.mean_log2_n, row.degdrop_mean_ops, row.kangaroo_mean_ops, row.rho_mean_ops, row.kangaroo_speedup_vs_rho
        ));
    }
    out.push_str("    ]\n");
    out.push_str("  },\n");

    // Panel 3
    out.push_str("  \"panel3\": {\n");
    out.push_str(&format!("    \"curves_count\": {},\n", p3.curves_count));
    out.push_str(&format!("    \"transcripts_total\": {},\n", p3.transcripts_total));
    out.push_str(&format!("    \"simulator_exact_matches\": {},\n", p3.simulator_exact_matches));
    out.push_str(&format!("    \"coeff_identity_exact_matches\": {},\n", p3.coeff_identity_exact_matches));
    out.push_str(&format!("    \"auc_tminus1_share_sum_lsb\": {:.6},\n", p3.auc_tminus1_share_sum_lsb));
    out.push_str(&format!("    \"auc_tminus1_feldman_x_lsb\": {:.6},\n", p3.auc_tminus1_feldman_x_lsb));
    out.push_str(&format!("    \"auc_tminus1_sim_offset_lsb\": {:.6},\n", p3.auc_tminus1_sim_offset_lsb));
    out.push_str(&format!("    \"auc_tminus1_feldman_x_msb\": {:.6},\n", p3.auc_tminus1_feldman_x_msb));
    out.push_str(&format!("    \"auc_t_share_control_lsb\": {:.6},\n", p3.auc_t_share_control_lsb));
    out.push_str(&format!("    \"mi_raw_share_sum_lsb\": {:.6},\n", p3.mi_raw_share_sum_lsb));
    out.push_str(&format!("    \"mi_bc_share_sum_lsb\": {:.6},\n", p3.mi_bc_share_sum_lsb));
    out.push_str(&format!("    \"mi_raw_feldman_x_lsb\": {:.6},\n", p3.mi_raw_feldman_x_lsb));
    out.push_str(&format!("    \"mi_bc_feldman_x_lsb\": {:.6},\n", p3.mi_bc_feldman_x_lsb));
    out.push_str(&format!("    \"mi_raw_feldman_x_msb\": {:.6},\n", p3.mi_raw_feldman_x_msb));
    out.push_str(&format!("    \"mi_bc_feldman_x_msb\": {:.6},\n", p3.mi_bc_feldman_x_msb));
    out.push_str(&format!("    \"mi_raw_t_share_control_lsb\": {:.6},\n", p3.mi_raw_t_share_control_lsb));
    out.push_str(&format!("    \"mi_bc_t_share_control_lsb\": {:.6},\n", p3.mi_bc_t_share_control_lsb));
    out.push_str(&format!("    \"pedersen_zk_total\": {},\n", p3.pedersen_zk_total));
    out.push_str(&format!("    \"pedersen_zk_exact\": {},\n", p3.pedersen_zk_exact));
    out.push_str(&format!("    \"additive_dkg_total\": {},\n", p3.additive_dkg_total));
    out.push_str(&format!("    \"additive_dkg_exact\": {},\n", p3.additive_dkg_exact));
    out.push_str(&format!("    \"additive_dkg_auc_lsb\": {:.6},\n", p3.additive_dkg_auc_lsb));
    out.push_str(&format!("    \"additive_dkg_mi_bc_lsb\": {:.6}\n", p3.additive_dkg_mi_bc_lsb));
    out.push_str("  },\n");

    // Panel 4
    out.push_str("  \"panel4\": {\n");
    out.push_str(&format!("    \"curves_count\": {},\n", p4.curves_count));
    out.push_str(&format!("    \"targets_per_arm\": {},\n", p4.targets_per_arm));
    out.push_str(&format!("    \"lagrange_verified\": {},\n", p4.lagrange_verified));
    out.push_str(&format!("    \"kangaroo_verified\": {},\n", p4.kangaroo_verified));
    out.push_str(&format!("    \"rho_bare_verified\": {},\n", p4.rho_bare_verified));
    out.push_str(&format!("    \"rho_feldman_verified\": {},\n", p4.rho_feldman_verified));
    out.push_str(&format!("    \"extrapolation_probes\": {},\n", p4.extrapolation_probes));
    out.push_str(&format!("    \"extrapolation_solves\": {},\n", p4.extrapolation_solves));
    out.push_str(&format!("    \"lagrange_ols_slope\": {:.6},\n", p4.lagrange_ols_slope));
    out.push_str(&format!("    \"kangaroo_ols_slope\": {:.6},\n", p4.kangaroo_ols_slope));
    out.push_str(&format!("    \"rho_bare_ols_slope\": {:.6},\n", p4.rho_bare_ols_slope));
    out.push_str(&format!("    \"rho_feldman_ols_slope\": {:.6},\n", p4.rho_feldman_ols_slope));
    out.push_str(&format!("    \"rho_bare_mean_s\": {:.6},\n", p4.rho_bare_mean_s));
    out.push_str(&format!("    \"rho_feldman_mean_s\": {:.6},\n", p4.rho_feldman_mean_s));
    out.push_str(&format!("    \"feldman_over_bare_ratio\": {:.6},\n", p4.feldman_over_bare_ratio));
    out.push_str(&format!("    \"welch_z_feldman_vs_bare\": {:.6},\n", p4.welch_z_feldman_vs_bare));
    out.push_str("    \"by_bits\": [\n");
    for (i, row) in p4.by_bits.iter().enumerate() {
        let comma = if i + 1 < p4.by_bits.len() { "," } else { "" };
        out.push_str(&format!(
            "      {{\"bits\": {}, \"mean_log2_n\": {:.4}, \"lagrange_mean_ops\": {:.4}, \"kangaroo_mean_ops\": {:.4}, \"rho_bare_mean_ops\": {:.4}, \"rho_feldman_mean_ops\": {:.4}, \"feldman_over_bare_ratio\": {:.4}}}{comma}\n",
            row.bits, row.mean_log2_n, row.lagrange_mean_ops, row.kangaroo_mean_ops, row.rho_bare_mean_ops, row.rho_feldman_mean_ops, row.feldman_over_bare_ratio
        ));
    }
    out.push_str("    ]\n");
    out.push_str("  }\n");
    out.push_str("}\n");
    out
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = PathBuf::from("SEEDS.json");
    let mut out_path = PathBuf::from("results/measurements.json");
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = PathBuf::from(&args[i]);
            }
            "--out" => {
                i += 1;
                out_path = PathBuf::from(&args[i]);
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }

    let t0 = Instant::now();
    let seeds_src = fs::read_to_string(&seeds_path)
        .unwrap_or_else(|e| panic!("failed to read {}: {e}", seeds_path.display()));
    let root = JsonParser::new(&seeds_src).parse_val();

    let thresholds: Vec<(usize, usize)> = root
        .get("thresholds")
        .as_arr()
        .iter()
        .map(|v| (v.get("t").as_u64() as usize, v.get("n").as_u64() as usize))
        .collect();

    let p1_cfg = root.get("panel1_positive_control_a");
    let p1_curves = parse_curves(p1_cfg.get("curves").as_arr());
    let (p1_res, rho_mean_map) = run_panel1(
        &p1_curves,
        &thresholds,
        p1_cfg.get("vss_trials_per_curve_threshold").as_u64() as usize,
        p1_cfg.get("rho_trials_per_curve").as_u64() as usize,
        p1_cfg.get("seed").as_u64(),
    );

    let p2_cfg = root.get("panel2_fault_collapse_b");
    let degdrop_ts: Vec<usize> = p2_cfg
        .get("degree_drop_thresholds")
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as usize)
        .collect();
    let p2_res = run_panel2(
        &p1_curves,
        p2_cfg.get("trials_per_curve").as_u64() as usize,
        &degdrop_ts,
        p2_cfg.get("biased_top_coeff_threshold").as_u64() as usize,
        &rho_mean_map,
        p2_cfg.get("seed").as_u64(),
    );

    let p3_cfg = root.get("panel3_cold_simulator_wall");
    let p3_curves = parse_curves(p3_cfg.get("curves").as_arr());
    let dkg_ms: Vec<usize> = p3_cfg
        .get("additive_dkg_m_values")
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as usize)
        .collect();
    let p3_res = run_panel3(&Panel3Config {
        curves: &p3_curves,
        thresholds: &thresholds,
        transcripts_per_curve: p3_cfg.get("transcripts_per_curve").as_u64() as usize,
        pedersen_zk_per_curve: p3_cfg.get("pedersen_zk_per_curve").as_u64() as usize,
        dkg_m_values: &dkg_ms,
        dkg_per_curve_m: p3_cfg.get("additive_dkg_per_curve_m").as_u64() as usize,
        mi_bins: p3_cfg.get("mi_bins").as_u64() as usize,
        seed: p3_cfg.get("seed").as_u64(),
    });

    let p4_cfg = root.get("panel4_e2e_benchmarks");
    let p4_res = run_panel4(
        &p3_curves,
        p4_cfg.get("targets_per_curve").as_u64() as usize,
        p4_cfg.get("threshold_t").as_u64() as usize,
        p4_cfg.get("seed").as_u64(),
    );

    let falsifier_triggered = (p3_res.auc_tminus1_feldman_x_lsb - 0.5).abs() > 0.05
        || (p3_res.auc_tminus1_share_sum_lsb - 0.5).abs() > 0.05
        || p3_res.mi_bc_feldman_x_lsb > 0.05
        || p3_res.mi_bc_share_sum_lsb > 0.05
        || p4_res.rho_feldman_ols_slope < 0.43
        || (p4_res.feldman_over_bare_ratio < 0.75 && p4_res.welch_z_feldman_vs_bare < -3.0);

    let elapsed_s = t0.elapsed().as_secs_f64();
    let json = format_measurements_json(
        elapsed_s,
        &p1_res,
        &p2_res,
        &p3_res,
        &p4_res,
        falsifier_triggered,
    );

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output dir");
        }
    }
    fs::write(&out_path, &json).expect("write measurements JSON");

    println!(
        "Wave 91A complete in {elapsed_s:.3}s | falsifier={falsifier_triggered} | \
         P1: Feldman={}/{}, Lag={}/{} (OLS={:.4}, 22b={:.1}x), Ped={}/{} | \
         P2: DegDrop={}/{}, Kang={}/{} (OLS={:.4} vs Rho={:.4}) | \
         P3: Sim={}/{}, AUC_fx={:.4}, MI_bc={:.6} vs Ctrl={:.4}/{:.4} | \
         P4: Bare={}/{} (OLS={:.4}) vs FeldRho={}/{} (OLS={:.4}, ratio={:.4}x, Z={:+.2}), Extrap={}/{}",
        p1_res.feldman_honest_shares_passed,
        p1_res.feldman_honest_shares_checked,
        p1_res.lagrange_reconstructed,
        p1_res.vss_trials,
        p1_res.lagrange_ols_slope,
        p1_res.speedup_22b,
        p1_res.pedersen_trapdoor_forgeries,
        p1_res.vss_trials,
        p2_res.degdrop_verified,
        p2_res.degdrop_trials,
        p2_res.biased_verified,
        p2_res.biased_trials,
        p2_res.kangaroo_ols_slope,
        p2_res.rho_ols_slope,
        p3_res.simulator_exact_matches,
        p3_res.transcripts_total,
        p3_res.auc_tminus1_feldman_x_lsb,
        p3_res.mi_bc_feldman_x_lsb,
        p3_res.auc_t_share_control_lsb,
        p3_res.mi_bc_t_share_control_lsb,
        p4_res.rho_bare_verified,
        p4_res.targets_per_arm,
        p4_res.rho_bare_ols_slope,
        p4_res.rho_feldman_verified,
        p4_res.targets_per_arm,
        p4_res.rho_feldman_ols_slope,
        p4_res.feldman_over_bare_ratio,
        p4_res.welch_z_feldman_vs_bare,
        p4_res.extrapolation_solves,
        p4_res.extrapolation_probes,
    );
}

// ============================================================================
// Unit Tests (< 2s under `timeout 15 cargo test --release`)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    fn sample_curve() -> CurveSpec {
        let c = CurveSpec {
            label: "test-12b".to_string(),
            bits: 12,
            p: 3163,
            a: 1,
            b: 45,
            n_prime: 3079,
            gx: 4,
            gy: 2742,
        };
        c.verify_valid_prime_order();
        c
    }

    #[test]
    fn test_lagrange_and_feldman_vss() {
        let c = sample_curve();
        let g = c.generator();
        let n = c.n_prime;
        let coeffs = [1234u64, 567, 890, 2101]; // t = 4
        let commits: Vec<Point> = coeffs.iter().map(|&a| c.mul(a, g)).collect();
        let shares: Vec<(u64, u64)> = (1..=7)
            .map(|i| (i, eval_poly_mod(&coeffs, i, n)))
            .collect();
        for &(x, y) in &shares {
            assert_eq!(c.mul(y, g), eval_commitment_poly(&c, &commits, x));
        }
        let (k_rec, _) = lagrange_at_zero(&shares[1..5], n);
        assert_eq!(k_rec, 1234);
    }

    #[test]
    fn test_feldman_simulator_exact_identity() {
        let c = sample_curve();
        let g = c.generator();
        let n = c.n_prime;
        let coeffs = [2451u64, 913, 1777, 421, 1999]; // t = 5
        let commits: Vec<Point> = coeffs.iter().map(|&a| c.mul(a, g)).collect();
        let q = commits[0];
        let tminus1: Vec<(u64, u64)> = (1..5)
            .map(|i| (i, eval_poly_mod(&coeffs, i, n)))
            .collect();
        let (f0, l0) = build_tminus1_simulator_polys(&tminus1, n);
        assert_eq!(f0[0], 0);
        assert_eq!(l0[0], 1);
        for j in 0..5 {
            let sim_c = c.add(c.mul(f0[j], g), c.mul(l0[j], q));
            assert_eq!(sim_c, commits[j]);
        }
    }

    #[test]
    fn test_pedersen_equivocation_and_binding() {
        let c = sample_curve();
        let g = c.generator();
        let n = c.n_prime;
        let s = 1733u64;
        let h = c.mul(s, g);
        let k = 888u64;
        let r = 1991u64;
        let d0 = c.add(c.mul(k, g), c.mul(r, h));

        let k_prime = 2500u64;
        let r_prime = add_mod(r, mul_mod(sub_mod(k, k_prime, n), inv_mod(s, n), n), n);
        assert_eq!(c.add(c.mul(k_prime, g), c.mul(r_prime, h)), d0);

        let s_extracted = mul_mod(
            sub_mod(k_prime, k, n),
            inv_mod(sub_mod(r, r_prime, n), n),
            n,
        );
        assert_eq!(s_extracted, s);
    }

    #[test]
    fn test_pollard_kangaroo_biased_top_coeff() {
        let c = sample_curve();
        let g = c.generator();
        let n = c.n_prime;
        let w = isqrt_u64(n);
        let mut rng = SplitMix64::new(42);
        for _ in 0..16 {
            let k = rng.nonzero_mod(n);
            let a_top = rng.range_u64(w);
            let coeffs = [k, rng.range_u64(n), a_top];
            let shares = [
                (1u64, eval_poly_mod(&coeffs, 1, n)),
                (2u64, eval_poly_mod(&coeffs, 2, n)),
            ];
            let (k0, _) = lagrange_at_zero(&shares, n);
            let c_fac = mul_mod(n - 1, n - 2, n);
            let q = c.mul(k, g);
            let out = pollard_kangaroo(&c, c.mul(c_fac, g), c.sub(q, c.mul(k0, g)), w, &mut rng);
            assert!(out.verified);
            let k_rec = add_mod(k0, mul_mod(c_fac, out.recovered, n), n);
            assert_eq!(k_rec, k);
        }
    }

    #[test]
    fn test_pollard_rho_bare_and_feldman_augmented() {
        let c = sample_curve();
        let g = c.generator();
        let n = c.n_prime;
        let mut rng = SplitMix64::new(999);
        for _ in 0..8 {
            let k = rng.nonzero_mod(n);
            let coeffs = [k, rng.nonzero_mod(n), rng.nonzero_mod(n), rng.nonzero_mod(n)];
            let commits: Vec<Point> = coeffs.iter().map(|&a| c.mul(a, g)).collect();
            let q = commits[0];
            let tminus1: Vec<(u64, u64)> = (1..4)
                .map(|i| (i, eval_poly_mod(&coeffs, i, n)))
                .collect();

            let r_plain = pollard_rho_w16_plain(&c, q, &mut rng);
            assert!(r_plain.verified && r_plain.recovered == k);

            let r_bare = pollard_rho_w16_neg_bare(&c, q, &mut rng);
            assert!(r_bare.verified && r_bare.recovered == k);

            let r_feld = pollard_rho_w16_neg_feldman(&c, q, &commits, &tminus1, &mut rng);
            assert!(r_feld.verified && r_feld.recovered == k);
        }
    }

    #[test]
    fn test_statistics_helpers() {
        let xs = [1.0, 2.0, 3.0, 4.0];
        let ys = [2.0, 4.0, 6.0, 8.0];
        assert!((ols_slope(&xs, &ys) - 2.0).abs() < 1e-12);
        let auc = roc_auc(&[0.1, 0.2, 0.8, 0.9], &[0, 0, 1, 1]);
        assert!((auc - 1.0).abs() < 1e-12);
        let (_, mi_bc, _) = mutual_info_bc(&[0, 1, 0, 1, 0, 1, 0, 1], &[0, 1, 0, 1, 0, 1, 0, 1], 2, 2);
        assert!(mi_bc > 0.9);
    }
}
