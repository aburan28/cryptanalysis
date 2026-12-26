#![forbid(unsafe_code)]

//! Wave 54B (`PRIME-SOS-QUBO-LANDSCAPE-20261225`):
//! Zero-dependency Rust audit of:
//! - Panel 1: QUBO/Ising hypercube energy-landscape autocorrelation, Walsh-Hadamard
//!   spectrum, strict local-minima explosion, and steepest-descent basins on 32
//!   prime-order E(F_p) curves (b in {10, 12, 14, 16}) vs anomalous p-adic lift
//!   and convex QUBO positive controls.
//! - Panel 2: Degree-2 and Degree-4 Lasserre/SoS PSD moment-matrix relaxations and
//!   Goemans-Williamson random-hyperplane rounding (b in {6, 8, 10, 12}) vs planted
//!   Ising ferromagnet, planted Max-Cut, and anomalous p-adic lift controls.
//! - Panel 3: Live steepest-descent restarts, Simulated Annealing (SA), and
//!   8-replica Parallel Tempering (PT) vs matched W=16 cycle-free Pollard rho (12..18b).

use std::collections::HashMap;
use std::f64::consts::PI;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG
// ============================================================================

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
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

    pub fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn next_normal_pair(&mut self) -> (f64, f64) {
        let u1 = self.next_f64().max(1e-15);
        let u2 = self.next_f64();
        let r = (-2.0 * u1.ln()).sqrt();
        let theta = 2.0 * PI * u2;
        (r * theta.cos(), r * theta.sin())
    }
}

// ============================================================================
// 2. Modular Arithmetic, Primality, & Elliptic Curve Group Law
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % m as u128) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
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

pub fn is_prime(n: u64) -> bool {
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
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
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

pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mod_mul(t, t, p);
        while t2 != 1 {
            t2 = mod_mul(t2, t2, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub bits: usize,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
    pub is_j0: bool,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    Point::Aff(x, 0)
                } else {
                    Point::Aff(x, self.p - y)
                }
            }
        }
    }

    #[inline]
    pub fn double(&self, pt: Point) -> Point {
        let (x, y) = match pt {
            Point::Inf => return Point::Inf,
            Point::Aff(x, y) => (x, y),
        };
        if y == 0 {
            return Point::Inf;
        }
        let p = self.p;
        let num = mod_add(mod_mul(3, mod_mul(x, x, p), p), self.a, p);
        let den = mod_add(y, y, p);
        let inv = match mod_inv(den, p) {
            Some(v) => v,
            None => return Point::Inf,
        };
        let lam = mod_mul(num, inv, p);
        let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x, x, p), p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(x, x3, p), p), y, p);
        Point::Aff(x3, y3)
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let (x1, y1) = match p1 {
            Point::Inf => return p2,
            Point::Aff(x, y) => (x, y),
        };
        let (x2, y2) = match p2 {
            Point::Inf => return p1,
            Point::Aff(x, y) => (x, y),
        };
        let p = self.p;
        if x1 == x2 {
            if mod_add(y1, y2, p) == 0 {
                return Point::Inf;
            }
            return self.double(p1);
        }
        let num = mod_sub(y2, y1, p);
        let den = mod_sub(x2, x1, p);
        let inv = mod_inv(den, p).expect("distinct x mod prime p");
        let lam = mod_mul(num, inv, p);
        let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
        Point::Aff(x3, y3)
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    /// Exact Semaev 3rd summation polynomial S_3(x1, x2, x3) mod p.
    pub fn semaev_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let diff = mod_sub(x1, x2, p);
        let diff2 = mod_mul(diff, diff, p);
        let sum = mod_add(x1, x2, p);
        let prod = mod_mul(x1, x2, p);
        let x3_2 = mod_mul(x3, x3, p);

        let term2 = mod_mul(diff2, x3_2, p);
        let mid_inner = mod_add(
            mod_mul(sum, mod_add(prod, self.a, p), p),
            mod_mul(2, self.b, p),
            p,
        );
        let term1 = mod_mul(mod_mul(2, mid_inner, p), x3, p);
        let prod_sub_a = mod_sub(prod, self.a, p);
        let c_term = mod_sub(
            mod_mul(prod_sub_a, prod_sub_a, p),
            mod_mul(mod_mul(4, self.b, p), sum, p),
            p,
        );
        mod_add(mod_sub(term2, term1, p), c_term, p)
    }

    /// Generate first `count` canonical affine points (ascending x, y <= (p-1)/2).
    pub fn canonical_points(&self, count: usize) -> Vec<Point> {
        let mut pts = Vec::with_capacity(count);
        let half = (self.p - 1) >> 1;
        for x in 0..self.p {
            let rhs = mod_add(
                mod_add(
                    mod_mul(mod_mul(x, x, self.p), x, self.p),
                    mod_mul(self.a, x, self.p),
                    self.p,
                ),
                self.b,
                self.p,
            );
            if let Some(y0) = sqrt_mod_p(rhs, self.p) {
                let y = if y0 <= half { y0 } else { self.p - y0 };
                pts.push(Point::Aff(x, y));
                if pts.len() == count {
                    break;
                }
            }
        }
        pts
    }
}

fn find_point_on_curve(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<Point> {
    for _ in 0..256 {
        let x = rng.gen_range(p);
        let rhs = mod_add(
            mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(a, x, p), p),
            b,
            p,
        );
        if let Some(y) = sqrt_mod_p(rhs, p) {
            if y != 0 {
                return Some(Point::Aff(x, y));
            }
        }
    }
    None
}

/// Find unique prime order N in (min_order, p + 1 + 2*sqrt(p)] via Hasse-interval BSGS.
fn prove_prime_order_bsgs(c: &Curve, pt: Point, min_order: u64) -> Option<u64> {
    let p = c.p;
    let h = (2.0 * (p as f64).sqrt()).floor() as u64;
    let lo = (p + 1).saturating_sub(h).max(min_order + 1);
    let hi = p + 1 + h;
    if lo > hi {
        return None;
    }
    let span = hi - lo + 1;
    let m = ((span as f64).sqrt().ceil() as u64).max(1);
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.entry(c.neg(cur)).or_insert(j);
        cur = c.add(cur, pt);
    }
    let giant = cur; // +[m]P, so gamma = [lo + i*m]P == -[j]P <=> [lo + i*m + j]P == O
    let mut gamma = c.scalar_mul(lo, pt);
    let steps = span / m + 2;
    let mut found: Option<u64> = None;
    for i in 0..=steps {
        if let Some(&j) = baby.get(&gamma) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi && is_prime(cand) && c.scalar_mul(cand, pt) == Point::Inf {
                // For p >= 37, any prime in the Hasse interval has 2*cand > hi, so #E(F_p) = cand.
                if 2 * cand > hi {
                    found = Some(cand);
                    break;
                }
            }
        }
        gamma = c.add(gamma, giant);
    }
    found
}

/// Generate a strictly prime-order curve with b-bit prime p < 2^b and prime order N > 2^b.
pub fn generate_prime_order_curve(bits: usize, is_j0: bool, rng: &mut SplitMix64) -> Curve {
    let two_b = 1u64 << bits;
    let h_est = (2.0 * (two_b as f64).sqrt()).floor() as u64;
    // Pick primes p near 2^b so Hasse interval reaches strictly above 2^b.
    let p_lo = two_b.saturating_sub(h_est / 2 + 16).max(37);
    let mut primes = Vec::new();
    for cand in p_lo..two_b {
        if is_prime(cand) {
            primes.push(cand);
        }
    }
    assert!(!primes.is_empty(), "no primes near 2^{bits}");
    for _attempt in 0..200_000 {
        let p = primes[rng.gen_range(primes.len() as u64) as usize];
        let a = if is_j0 { 0 } else { 1 + rng.gen_range(p - 1) };
        let b = 1 + rng.gen_range(p - 1);
        let disc = mod_add(
            mod_mul(4, mod_mul(a, mod_mul(a, a, p), p), p),
            mod_mul(27, mod_mul(b, b, p), p),
            p,
        );
        if disc == 0 {
            continue;
        }
        let pt = match find_point_on_curve(p, a, b, rng) {
            Some(pt) => pt,
            None => continue,
        };
        let tmp = Curve {
            bits,
            p,
            a,
            b,
            order: 0,
            gen: pt,
            is_j0,
        };
        if let Some(ord) = prove_prime_order_bsgs(&tmp, pt, two_b) {
            return Curve {
                bits,
                p,
                a,
                b,
                order: ord,
                gen: pt,
                is_j0,
            };
        }
    }
    panic!("failed to generate prime-order curve at {bits} bits");
}

// ============================================================================
// 3. Anomalous Curve (#E(F_p) = p) & Smart's p-adic Formal-Group Lift
// ============================================================================

#[derive(Clone, Debug)]
pub struct AnomalousCurve {
    pub curve: Curve,
    pub a_lift: u128,
    pub b_lift: u128,
    pub inv_phi_gen: u64,
}

#[derive(Clone, Copy, Debug)]
struct ProjPt {
    x: u128,
    y: u128,
    z: u128,
}

#[inline]
fn m128_add(a: u128, b: u128, m: u128) -> u128 {
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

#[inline]
fn m128_sub(a: u128, b: u128, m: u128) -> u128 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
fn m128_mul(a: u128, b: u128, m: u128) -> u128 {
    (a * b) % m
}

/// Complete Bosma-Lenstra / Renes-Costello-Batina projective addition over Z / m Z.
fn proj_add(p1: ProjPt, p2: ProjPt, a: u128, b3: u128, m: u128) -> ProjPt {
    let b0 = m128_mul(p1.x, p2.x, m);
    let b1 = m128_mul(p1.y, p2.y, m);
    let b2 = m128_mul(p1.z, p2.z, m);

    let a1 = m128_sub(
        m128_mul(m128_add(p1.x, p1.y, m), m128_add(p2.x, p2.y, m), m),
        m128_add(b0, b1, m),
        m,
    );
    let a2 = m128_sub(
        m128_mul(m128_add(p1.x, p1.z, m), m128_add(p2.x, p2.z, m), m),
        m128_add(b0, b2, m),
        m,
    );
    let a3 = m128_sub(
        m128_mul(m128_add(p1.y, p1.z, m), m128_add(p2.y, p2.z, m), m),
        m128_add(b1, b2, m),
        m,
    );

    let a_a2 = m128_mul(a, a2, m);
    let b3_b2 = m128_mul(b3, b2, m);
    let u = m128_add(a_a2, b3_b2, m);
    let b1_minus_u = m128_sub(b1, u, m);
    let b1_plus_u = m128_add(b1, u, m);

    let a_b0 = m128_mul(a, b0, m);
    let b3_a2 = m128_mul(b3, a2, m);
    let a2_b2 = m128_mul(m128_mul(a, a, m), b2, m);
    let v = m128_sub(m128_add(a_b0, b3_a2, m), a2_b2, m);

    let w = m128_add(m128_mul(3 % m, b0, m), m128_mul(a, b2, m), m);

    let x3 = m128_sub(m128_mul(a1, b1_minus_u, m), m128_mul(a3, v, m), m);
    let y3 = m128_add(m128_mul(w, v, m), m128_mul(b1_plus_u, b1_minus_u, m), m);
    let z3 = m128_add(m128_mul(a3, b1_plus_u, m), m128_mul(a1, w, m), m);
    ProjPt {
        x: x3,
        y: y3,
        z: z3,
    }
}

fn proj_scalar_mul(mut k: u64, mut base: ProjPt, a: u128, b3: u128, m: u128) -> ProjPt {
    let mut acc = ProjPt { x: 0, y: 1, z: 0 };
    while k > 0 {
        if k & 1 == 1 {
            acc = proj_add(acc, base, a, b3, m);
        }
        base = proj_add(base, base, a, b3, m);
        k >>= 1;
    }
    acc
}

impl AnomalousCurve {
    /// Raw Smart p-adic elliptic logarithm phi_p(R) in Z/pZ.
    fn raw_phi(&self, pt: Point) -> u64 {
        let p = self.curve.p as u128;
        let p2 = p * p;
        let (x0, y0) = match pt {
            Point::Inf => return 0,
            Point::Aff(x, y) => (x as u128, y as u128),
        };
        // Hensel lift y^2 = x^3 + a_lift*x + b_lift (mod p^2).
        let rhs = m128_add(
            m128_add(
                m128_mul(m128_mul(x0, x0, p2), x0, p2),
                m128_mul(self.a_lift, x0, p2),
                p2,
            ),
            self.b_lift,
            p2,
        );
        let diff = m128_sub(rhs, m128_mul(y0, y0, p2), p2);
        assert_eq!(diff % p, 0, "point must satisfy curve mod p");
        let r = (diff / p) as u64;
        let inv_2y = mod_inv((2 * y0 % p) as u64, self.curve.p).expect("2y != 0 mod p");
        let dy = mod_mul(r, inv_2y, self.curve.p) as u128;
        let y_lift = m128_add(y0, p * dy, p2);
        let b3 = m128_mul(3, self.b_lift, p2);
        let lifted = ProjPt {
            x: x0,
            y: y_lift,
            z: 1,
        };
        let p_times = proj_scalar_mul(self.curve.p, lifted, self.a_lift, b3, p2);
        // [p]R = O mod p => X == 0 (mod p), Z == 0 (mod p), Y != 0 (mod p).
        assert_eq!(p_times.x % p, 0, "Smart lift X must vanish mod p");
        let x_div_p = (p_times.x / p) as u64;
        let y_mod_p = (p_times.y % p) as u64;
        let inv_y = mod_inv(y_mod_p, self.curve.p).expect("Smart lift Y != 0 mod p");
        mod_mul(x_div_p, inv_y, self.curve.p)
    }

    /// Normalized p-adic formal-group logarithm psi(R) = k (mod p) for R = [k]P.
    pub fn psi(&self, pt: Point) -> u64 {
        mod_mul(self.raw_phi(pt), self.inv_phi_gen, self.curve.p)
    }
}

/// Generate a true anomalous curve (#E(F_p) = p) with prime p > 2^bits.
pub fn generate_anomalous_curve(bits: usize, rng: &mut SplitMix64) -> AnomalousCurve {
    let mut p = (1u64 << bits) + 1;
    while !is_prime(p) {
        p += 2;
    }
    let p_u128 = p as u128;
    for _ in 0..500_000 {
        let a = 1 + rng.gen_range(p - 1);
        let b = 1 + rng.gen_range(p - 1);
        let disc = mod_add(
            mod_mul(4, mod_mul(a, mod_mul(a, a, p), p), p),
            mod_mul(27, mod_mul(b, b, p), p),
            p,
        );
        if disc == 0 {
            continue;
        }
        let pt = match find_point_on_curve(p, a, b, rng) {
            Some(pt) => pt,
            None => continue,
        };
        let curve = Curve {
            bits,
            p,
            a,
            b,
            order: p,
            gen: pt,
            is_j0: false,
        };
        if curve.scalar_mul(p, pt) == Point::Inf {
            // Certified #E(F_p) = p by Hasse bound (p >= 11).
            for b_bump in 0u128..4 {
                let cand = AnomalousCurve {
                    curve: curve.clone(),
                    a_lift: a as u128,
                    b_lift: (b as u128) + b_bump * p_u128,
                    inv_phi_gen: 1,
                };
                let phi_g = cand.raw_phi(pt);
                if phi_g != 0 {
                    let inv = mod_inv(phi_g, p).unwrap();
                    let ready = AnomalousCurve {
                        curve,
                        a_lift: a as u128,
                        b_lift: (b as u128) + b_bump * p_u128,
                        inv_phi_gen: inv,
                    };
                    // Quick sanity check on [2]P and [3]P.
                    let p2 = ready.curve.double(pt);
                    let p3 = ready.curve.add(p2, pt);
                    assert_eq!(ready.psi(pt), 1);
                    assert_eq!(ready.psi(p2), 2);
                    assert_eq!(ready.psi(p3), 3);
                    return ready;
                }
            }
        }
    }
    panic!("failed to generate anomalous curve at {bits} bits");
}

// ============================================================================
// 4. Fast Walsh-Hadamard Transform (Spin Basis s_j = 2*bit_j - 1)
// ============================================================================

/// Exact in-place spin-basis Walsh-Hadamard transform of length 2^b.
/// Output `buf[mask]` = E_s[ f(s) * prod_{j in mask} s_j ] where s_j = 2*((k>>j)&1) - 1.
pub fn fwht_spin(buf: &mut [f64], bits: usize) {
    let n = 1usize << bits;
    assert_eq!(buf.len(), n);
    for j in 0..bits {
        let step = 1usize << j;
        let block = step << 1;
        let mut i = 0usize;
        while i < n {
            for k in 0..step {
                let u = buf[i + k];
                let v = buf[i + k + step];
                buf[i + k] = u + v;
                buf[i + k + step] = v - u;
            }
            i += block;
        }
    }
    let scale = 1.0 / (n as f64);
    for x in buf.iter_mut() {
        *x *= scale;
    }
}

#[derive(Clone, Debug)]
pub struct WalshSpectrum {
    pub var_total: f64,
    pub frac_deg1: f64,
    pub frac_deg2: f64,
    pub frac_deg4: f64,
    pub mean_degree: f64,
}

pub fn walsh_spectrum_from_coeffs(coeffs: &[f64]) -> WalshSpectrum {
    let mut var_total = 0.0;
    let mut e1 = 0.0;
    let mut e2 = 0.0;
    let mut e4 = 0.0;
    let mut deg_sum = 0.0;
    for (mask, &c) in coeffs.iter().enumerate().skip(1) {
        let c2 = c * c;
        let d = mask.count_ones() as usize;
        var_total += c2;
        deg_sum += (d as f64) * c2;
        if d <= 1 {
            e1 += c2;
        }
        if d <= 2 {
            e2 += c2;
        }
        if d <= 4 {
            e4 += c2;
        }
    }
    let denom = var_total.max(1e-30);
    WalshSpectrum {
        var_total,
        frac_deg1: e1 / denom,
        frac_deg2: e2 / denom,
        frac_deg4: e4 / denom,
        mean_degree: deg_sum / denom,
    }
}

// ============================================================================
// 5. Energy Potentials & Panel 1 Landscape Metrics
// ============================================================================

#[inline]
pub fn torus_dist(a: u64, b: u64, p: u64) -> u64 {
    let d = a.abs_diff(b);
    d.min(p - d)
}

#[inline]
pub fn eval_l1_torus_x(pt: Point, x_q: u64, p: u64) -> f64 {
    match pt {
        Point::Inf => 1.0,
        Point::Aff(x, _) => (torus_dist(x, x_q, p) as f64) / (p as f64),
    }
}

#[inline]
pub fn eval_hamming_x(pt: Point, x_q: u64, bits: usize) -> f64 {
    match pt {
        Point::Inf => 1.0,
        Point::Aff(x, _) => ((x ^ x_q).count_ones() as f64) / (bits as f64),
    }
}

#[inline]
pub fn eval_l2_xy(pt: Point, x_q: u64, y_q: u64, p: u64) -> f64 {
    match pt {
        Point::Inf => 1.0,
        Point::Aff(x, y) => {
            let dx = torus_dist(x, x_q, p) as f64;
            let dy = torus_dist(y, y_q, p) as f64;
            let pf = p as f64;
            (dx * dx + dy * dy) / (pf * pf)
        }
    }
}

#[inline]
pub fn eval_convex_qubo(k: usize, k_star: usize, bits: usize) -> f64 {
    let hd = (k ^ k_star).count_ones() as i64;
    let m = (bits as i64 - 2 * hd) as f64; // s^T s* in [-b, b]
    let bf = bits as f64;
    -(m * m) / bf - 4.0 * m + 5.0 * bf
}

#[derive(Clone, Debug)]
pub struct LandscapeStats {
    pub bits: usize,
    pub curve_idx: usize,
    pub curve_kind: String,
    pub potential: String,
    pub p: u64,
    pub order: u64,
    pub exact_exhaustive: bool,
    pub states_evaluated: usize,
    pub rho_1: f64,
    pub walsh_mean_deg: f64,
    pub walsh_frac_deg2: f64,
    pub strict_local_minima: f64,
    pub nonstrict_local_minima: f64,
    pub expected_null_minima: f64,
    pub strict_minima_ratio: f64,
    pub basin_fraction: f64,
    pub mean_sd_steps: f64,
    pub max_sd_steps: usize,
}

/// Exhaustive analysis on all 2^b vertices of the b-bit hypercube.
#[allow(clippy::too_many_arguments)]
pub fn analyze_landscape_exhaustive(
    bits: usize,
    curve_idx: usize,
    curve_kind: &str,
    potential: &str,
    p: u64,
    order: u64,
    energies: &[f64],
    is_solution: &[bool],
) -> LandscapeStats {
    let n = 1usize << bits;
    assert_eq!(energies.len(), n);
    assert_eq!(is_solution.len(), n);

    // 1. Exact 1-bit-flip autocorrelation across all b * 2^b directed edges.
    let mean_e: f64 = energies.iter().sum::<f64>() / (n as f64);
    let mut var_sum = 0.0;
    let mut cov_sum = 0.0;
    for k in 0..n {
        let dk = energies[k] - mean_e;
        var_sum += dk * dk;
        for j in 0..bits {
            let nb = k ^ (1 << j);
            cov_sum += dk * (energies[nb] - mean_e);
        }
    }
    let rho_1 = if var_sum > 1e-30 {
        cov_sum / ((bits as f64) * var_sum)
    } else {
        0.0
    };

    // 2. Exact Walsh-Hadamard spectrum.
    let mut coeffs = energies.to_vec();
    fwht_spin(&mut coeffs, bits);
    let ws = walsh_spectrum_from_coeffs(&coeffs);

    // 3. Exact local minima and deterministic steepest-descent next-hop table.
    let mut strict_min = 0usize;
    let mut nonstrict_min = 0usize;
    let mut next_hop = vec![usize::MAX; n];
    for k in 0..n {
        let ek = energies[k];
        let mut best_e = ek;
        let mut best_nb = usize::MAX;
        let mut is_strict = true;
        let mut is_nonstrict = true;
        for j in 0..bits {
            let nb = k ^ (1 << j);
            let enb = energies[nb];
            if enb <= ek {
                is_strict = false;
            }
            if enb < ek {
                is_nonstrict = false;
            }
            if enb < best_e {
                best_e = enb;
                best_nb = nb;
            }
        }
        if is_strict {
            strict_min += 1;
        }
        if is_nonstrict {
            nonstrict_min += 1;
        }
        next_hop[k] = best_nb;
    }

    // 4. Exact memoized DAG traversal for steepest-descent basin & step counts.
    let mut terminal = vec![usize::MAX; n];
    let mut steps = vec![0usize; n];
    let mut stack = Vec::with_capacity(bits + 4);
    for start in 0..n {
        if terminal[start] != usize::MAX {
            continue;
        }
        stack.clear();
        let mut cur = start;
        while terminal[cur] == usize::MAX && next_hop[cur] != usize::MAX {
            stack.push(cur);
            cur = next_hop[cur];
        }
        let (term_node, mut d) = if terminal[cur] != usize::MAX {
            (terminal[cur], steps[cur])
        } else {
            terminal[cur] = cur;
            steps[cur] = 0;
            (cur, 0)
        };
        while let Some(node) = stack.pop() {
            d += 1;
            terminal[node] = term_node;
            steps[node] = d;
        }
    }

    let mut basin_count = 0usize;
    let mut total_steps = 0usize;
    let mut max_steps = 0usize;
    for k in 0..n {
        if is_solution[terminal[k]] {
            basin_count += 1;
        }
        total_steps += steps[k];
        if steps[k] > max_steps {
            max_steps = steps[k];
        }
    }

    let expected_null = (n as f64) / ((bits + 1) as f64);
    LandscapeStats {
        bits,
        curve_idx,
        curve_kind: curve_kind.to_string(),
        potential: potential.to_string(),
        p,
        order,
        exact_exhaustive: true,
        states_evaluated: n,
        rho_1,
        walsh_mean_deg: ws.mean_degree,
        walsh_frac_deg2: ws.frac_deg2,
        strict_local_minima: strict_min as f64,
        nonstrict_local_minima: nonstrict_min as f64,
        expected_null_minima: expected_null,
        strict_minima_ratio: (strict_min as f64) / expected_null,
        basin_fraction: (basin_count as f64) / (n as f64),
        mean_sd_steps: (total_steps as f64) / (n as f64),
        max_sd_steps: max_steps,
    }
}

/// Certified sample analysis at b = 16 using 16,384 deterministic starts + exact FWHT.
#[allow(clippy::too_many_arguments)]
pub fn analyze_landscape_sampled(
    bits: usize,
    curve_idx: usize,
    curve_kind: &str,
    potential: &str,
    p: u64,
    order: u64,
    energies: &[f64],
    is_solution: &[bool],
    sample_size: usize,
    rng: &mut SplitMix64,
) -> LandscapeStats {
    let n = 1usize << bits;
    assert_eq!(energies.len(), n);

    // Exact FWHT on 2^16 = 65536 floats (< 0.5 ms).
    let mut coeffs = energies.to_vec();
    fwht_spin(&mut coeffs, bits);
    let ws = walsh_spectrum_from_coeffs(&coeffs);

    let mut sum_x = 0.0;
    let mut sum_y = 0.0;
    let mut sum_xx = 0.0;
    let mut sum_yy = 0.0;
    let mut sum_xy = 0.0;
    let mut strict_hits = 0usize;
    let mut nonstrict_hits = 0usize;
    let mut basin_hits = 0usize;
    let mut total_steps = 0usize;
    let mut max_steps = 0usize;

    for _ in 0..sample_size {
        let k = rng.gen_range(n as u64) as usize;
        let ek = energies[k];
        let mut is_strict = true;
        let mut is_nonstrict = true;
        for j in 0..bits {
            let enb = energies[k ^ (1 << j)];
            sum_x += ek;
            sum_y += enb;
            sum_xx += ek * ek;
            sum_yy += enb * enb;
            sum_xy += ek * enb;
            if enb <= ek {
                is_strict = false;
            }
            if enb < ek {
                is_nonstrict = false;
            }
        }
        if is_strict {
            strict_hits += 1;
        }
        if is_nonstrict {
            nonstrict_hits += 1;
        }

        // Steepest descent from sampled vertex k (bounded by 4*b steps).
        let mut cur = k;
        let mut st = 0usize;
        while st < 4 * bits {
            let ecur = energies[cur];
            let mut best_e = ecur;
            let mut best_nb = usize::MAX;
            for j in 0..bits {
                let nb = cur ^ (1 << j);
                let enb = energies[nb];
                if enb < best_e {
                    best_e = enb;
                    best_nb = nb;
                }
            }
            if best_nb == usize::MAX {
                break;
            }
            cur = best_nb;
            st += 1;
        }
        if is_solution[cur] {
            basin_hits += 1;
        }
        total_steps += st;
        if st > max_steps {
            max_steps = st;
        }
    }

    let m = (sample_size * bits) as f64;
    let vx = sum_xx - (sum_x * sum_x) / m;
    let vy = sum_yy - (sum_y * sum_y) / m;
    let cov = sum_xy - (sum_x * sum_y) / m;
    let rho_1 = if vx > 1e-30 && vy > 1e-30 {
        cov / (vx * vy).sqrt()
    } else {
        0.0
    };

    let scale_n = (n as f64) / (sample_size as f64);
    let est_strict = (strict_hits as f64) * scale_n;
    let est_nonstrict = (nonstrict_hits as f64) * scale_n;
    let expected_null = (n as f64) / ((bits + 1) as f64);

    LandscapeStats {
        bits,
        curve_idx,
        curve_kind: curve_kind.to_string(),
        potential: potential.to_string(),
        p,
        order,
        exact_exhaustive: false,
        states_evaluated: sample_size,
        rho_1,
        walsh_mean_deg: ws.mean_degree,
        walsh_frac_deg2: ws.frac_deg2,
        strict_local_minima: est_strict,
        nonstrict_local_minima: est_nonstrict,
        expected_null_minima: expected_null,
        strict_minima_ratio: est_strict / expected_null,
        basin_fraction: (basin_hits as f64) / (sample_size as f64),
        mean_sd_steps: (total_steps as f64) / (sample_size as f64),
        max_sd_steps: max_steps,
    }
}

// ============================================================================
// 6. Symmetric Eigensolver (Householder + Implicit QL, plus Jacobi Check)
// ============================================================================

/// Symmetric eigendecomposition of row-major n x n matrix `a` via Householder
/// tridiagonalization + implicit QL with Wilkinson shifts.
/// Returns (eigenvalues sorted descending, eigenvectors stored column-wise in row-major `v[row * n + col]`).
pub fn symmetric_eigen(a: &[f64], n: usize) -> (Vec<f64>, Vec<f64>) {
    assert_eq!(a.len(), n * n);
    if n == 0 {
        return (vec![], vec![]);
    }
    if n == 1 {
        return (vec![a[0]], vec![1.0]);
    }
    let mut z = a.to_vec();
    let mut d = vec![0.0f64; n];
    let mut e = vec![0.0f64; n];

    // Householder reduction to tridiagonal form (tred2).
    for i in (1..n).rev() {
        let l = i - 1;
        let mut h = 0.0;
        let mut scale = 0.0;
        if l > 0 {
            for k in 0..=l {
                scale += z[i * n + k].abs();
            }
            if scale == 0.0 {
                e[i] = z[i * n + l];
            } else {
                for k in 0..=l {
                    z[i * n + k] /= scale;
                    h += z[i * n + k] * z[i * n + k];
                }
                let f = z[i * n + l];
                let g = if f >= 0.0 { -h.sqrt() } else { h.sqrt() };
                e[i] = scale * g;
                h -= f * g;
                z[i * n + l] = f - g;
                let mut f_acc = 0.0;
                for j in 0..=l {
                    z[j * n + i] = z[i * n + j] / h;
                    let mut g_acc = 0.0;
                    for k in 0..=j {
                        g_acc += z[j * n + k] * z[i * n + k];
                    }
                    for k in (j + 1)..=l {
                        g_acc += z[k * n + j] * z[i * n + k];
                    }
                    e[j] = g_acc / h;
                    f_acc += e[j] * z[i * n + j];
                }
                let hh = f_acc / (h + h);
                for j in 0..=l {
                    let f_j = z[i * n + j];
                    let g_j = e[j] - hh * f_j;
                    e[j] = g_j;
                    for k in 0..=j {
                        z[j * n + k] -= f_j * e[k] + g_j * z[i * n + k];
                    }
                }
            }
        } else {
            e[i] = z[i * n + l];
        }
        d[i] = h;
    }
    d[0] = 0.0;
    e[0] = 0.0;
    for i in 0..n {
        if d[i] != 0.0 {
            for j in 0..i {
                let mut g = 0.0;
                for k in 0..i {
                    g += z[i * n + k] * z[k * n + j];
                }
                for k in 0..i {
                    z[k * n + j] -= g * z[k * n + i];
                }
            }
        }
        d[i] = z[i * n + i];
        z[i * n + i] = 1.0;
        for j in 0..i {
            z[j * n + i] = 0.0;
            z[i * n + j] = 0.0;
        }
    }

    // Implicit QL with Wilkinson shift (tql2).
    for i in 1..n {
        e[i - 1] = e[i];
    }
    e[n - 1] = 0.0;

    for l in 0..n {
        let mut iter = 0usize;
        loop {
            let mut m = l;
            while m < n - 1 {
                let dd = d[m].abs() + d[m + 1].abs();
                if e[m].abs() <= 1e-15 * dd {
                    break;
                }
                m += 1;
            }
            if m == l {
                break;
            }
            iter += 1;
            if iter > 100 {
                break;
            }
            let mut g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            let mut r = g.hypot(1.0);
            g = d[m] - d[l] + e[l] / (g + if g >= 0.0 { r } else { -r });
            let mut s = 1.0;
            let mut c = 1.0;
            let mut p = 0.0;
            for i in (l..m).rev() {
                let f = s * e[i];
                let b = c * e[i];
                r = f.hypot(g);
                e[i + 1] = r;
                if r == 0.0 {
                    d[i + 1] -= p;
                    e[m] = 0.0;
                    break;
                }
                s = f / r;
                c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                for k in 0..n {
                    let f_k = z[k * n + i + 1];
                    z[k * n + i + 1] = s * z[k * n + i] + c * f_k;
                    z[k * n + i] = c * z[k * n + i] - s * f_k;
                }
            }
            if r == 0.0 && m > l {
                continue;
            }
            d[l] -= p;
            e[l] = g;
            e[m] = 0.0;
        }
    }

    // Sort eigenvalues descending and permute columns of z.
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| d[j].total_cmp(&d[i]));
    let mut vals = vec![0.0; n];
    let mut vecs = vec![0.0; n * n];
    for (new_c, &old_c) in order.iter().enumerate() {
        vals[new_c] = d[old_c];
        for row in 0..n {
            vecs[row * n + new_c] = z[row * n + old_c];
        }
    }
    (vals, vecs)
}

/// Cyclic Jacobi symmetric eigendecomposition (used for independent cross-check).
pub fn jacobi_eigen(a: &[f64], n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut mat = a.to_vec();
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }
    for _sweep in 0..80 {
        let mut max_off = 0.0f64;
        for p in 0..n {
            for q in (p + 1)..n {
                max_off = max_off.max(mat[p * n + q].abs());
            }
        }
        if max_off < 1e-13 {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = mat[p * n + q];
                if apq.abs() < 1e-15 {
                    continue;
                }
                let app = mat[p * n + p];
                let aqq = mat[q * n + q];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;

                mat[p * n + p] = app - t * apq;
                mat[q * n + q] = aqq + t * apq;
                mat[p * n + q] = 0.0;
                mat[q * n + p] = 0.0;

                for r in 0..n {
                    if r != p && r != q {
                        let arp = mat[r * n + p];
                        let arq = mat[r * n + q];
                        mat[r * n + p] = c * arp - s * arq;
                        mat[p * n + r] = mat[r * n + p];
                        mat[r * n + q] = s * arp + c * arq;
                        mat[q * n + r] = mat[r * n + q];
                    }
                    let vrp = v[r * n + p];
                    let vrq = v[r * n + q];
                    v[r * n + p] = c * vrp - s * vrq;
                    v[r * n + q] = s * vrp + c * vrq;
                }
            }
        }
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| mat[j * n + j].total_cmp(&mat[i * n + i]));
    let mut vals = vec![0.0; n];
    let mut vecs = vec![0.0; n * n];
    for (nc, &oc) in order.iter().enumerate() {
        vals[nc] = mat[oc * n + oc];
        for r in 0..n {
            vecs[r * n + nc] = v[r * n + oc];
        }
    }
    (vals, vecs)
}

pub fn eigen_max_residual(a: &[f64], vals: &[f64], vecs: &[f64], n: usize) -> f64 {
    let mut max_err = 0.0f64;
    for col in 0..n {
        let lam = vals[col];
        for row in 0..n {
            let mut av = 0.0;
            for k in 0..n {
                av += a[row * n + k] * vecs[k * n + col];
            }
            let diff = (av - lam * vecs[row * n + col]).abs();
            if diff > max_err {
                max_err = diff;
            }
        }
    }
    max_err
}

// ============================================================================
// 7. Lasserre / SoS Degree-2 & Degree-4 Moment SDP + Goemans-Williamson Rounding
// ============================================================================

#[derive(Clone, Debug)]
pub struct MomentStructure {
    pub dim: usize,
    pub basis: Vec<usize>,
    pub classes: Vec<(usize, Vec<(usize, usize)>)>,
}

pub fn build_moment_structure(bits: usize, max_monomial_deg: usize) -> MomentStructure {
    let mut basis = vec![0usize];
    if max_monomial_deg >= 1 {
        for i in 0..bits {
            basis.push(1usize << i);
        }
    }
    if max_monomial_deg >= 2 {
        for i in 0..bits {
            for j in (i + 1)..bits {
                basis.push((1usize << i) | (1usize << j));
            }
        }
    }
    let dim = basis.len();
    let mut map: HashMap<usize, Vec<(usize, usize)>> = HashMap::new();
    for p in 0..dim {
        for q in 0..dim {
            let u = basis[p] ^ basis[q];
            map.entry(u).or_default().push((p, q));
        }
    }
    let mut classes: Vec<(usize, Vec<(usize, usize)>)> = map.into_iter().collect();
    classes.sort_by_key(|(u, _)| *u);
    MomentStructure {
        dim,
        basis,
        classes,
    }
}

/// Build symmetric objective matrix W such that v(s)^T W v(s) == sum_{|U| <= 2*max_deg} f_hat[U] chi_U(s).
pub fn build_lasserre_objective(ms: &MomentStructure, f_hat: &[f64]) -> Vec<f64> {
    let d = ms.dim;
    let mut w = vec![0.0; d * d];
    for (u, pairs) in &ms.classes {
        let coeff = if *u < f_hat.len() { f_hat[*u] } else { 0.0 };
        if coeff == 0.0 {
            continue;
        }
        let val = coeff / (pairs.len() as f64);
        for &(p, q) in pairs {
            w[p * d + q] = val;
        }
    }
    w
}

/// Exact closed-form projection onto the Lasserre moment-consistency affine subspace A.
fn project_moment_affine(z: &[f64], ms: &MomentStructure) -> Vec<f64> {
    let d = ms.dim;
    let mut out = vec![0.0; d * d];
    for (u, pairs) in &ms.classes {
        let avg = if *u == 0 {
            1.0
        } else {
            let mut s = 0.0;
            for &(p, q) in pairs {
                s += z[p * d + q];
            }
            s / (pairs.len() as f64)
        };
        for &(p, q) in pairs {
            out[p * d + q] = avg;
        }
    }
    out
}

/// Exact spectral projection onto the PSD cone.
fn project_psd(z: &[f64], d: usize) -> Vec<f64> {
    // Symmetrize first.
    let mut sym = vec![0.0; d * d];
    for i in 0..d {
        sym[i * d + i] = z[i * d + i];
        for j in (i + 1)..d {
            let v = 0.5 * (z[i * d + j] + z[j * d + i]);
            sym[i * d + j] = v;
            sym[j * d + i] = v;
        }
    }
    let (vals, vecs) = symmetric_eigen(&sym, d);
    let mut out = vec![0.0; d * d];
    for c in 0..d {
        let lam = vals[c];
        if lam <= 0.0 {
            continue;
        }
        for i in 0..d {
            let vi = lam * vecs[i * d + c];
            for j in i..d {
                let prod = vi * vecs[j * d + c];
                out[i * d + j] += prod;
            }
        }
    }
    for i in 0..d {
        for j in 0..i {
            out[i * d + j] = out[j * d + i];
        }
    }
    out
}

/// Solve min <W, M> s.t. M in A (Lasserre moment consistency, y_0 = 1) and M >= 0
/// via 2-block ADMM, returning a strictly feasible certified PSD moment matrix.
pub fn solve_lasserre_sdp(
    ms: &MomentStructure,
    w: &[f64],
    max_iters: usize,
) -> (Vec<f64>, f64, f64) {
    let d = ms.dim;
    let norm_w = w.iter().map(|x| x * x).sum::<f64>().sqrt();
    if norm_w < 1e-15 {
        let mut eye = vec![0.0; d * d];
        for i in 0..d {
            eye[i * d + i] = 1.0;
        }
        return (eye, 0.0, 1.0);
    }
    let inv_norm = 1.0 / norm_w;
    let c_scaled: Vec<f64> = w.iter().map(|&x| x * inv_norm).collect();

    // Initialize at identity moment matrix M = I.
    let mut y = vec![0.0; d * d];
    for i in 0..d {
        y[i * d + i] = 1.0;
    }
    let mut u = vec![0.0; d * d];
    let mut x = y.clone();
    let rho = 1.0f64;

    for iter in 0..max_iters {
        // X-update: Pi_A(Y - U - C / rho)
        let mut rhs = vec![0.0; d * d];
        for idx in 0..(d * d) {
            rhs[idx] = y[idx] - u[idx] - c_scaled[idx] / rho;
        }
        x = project_moment_affine(&rhs, ms);

        // Y-update: Pi_PSD(X + U)
        let mut tmp = vec![0.0; d * d];
        for idx in 0..(d * d) {
            tmp[idx] = x[idx] + u[idx];
        }
        let y_new = project_psd(&tmp, d);

        // Dual update + residual check
        let mut prim_sq = 0.0;
        let mut dual_sq = 0.0;
        for idx in 0..(d * d) {
            let r = x[idx] - y_new[idx];
            let s = y_new[idx] - y[idx];
            u[idx] += r;
            prim_sq += r * r;
            dual_sq += s * s;
        }
        y = y_new;
        if iter >= 20 && prim_sq.sqrt() < 1e-6 && dual_sq.sqrt() < 1e-6 {
            break;
        }
    }

    // Certify strict simultaneous feasibility: M_cert = (1 - eps) * X + eps * I >= 0 and in A.
    let (vals, _) = symmetric_eigen(&x, d);
    let min_eig = *vals.last().unwrap_or(&0.0);
    let mut m_cert = x;
    if min_eig < 0.0 {
        let eps = (-min_eig) / (1.0 - min_eig) + 1e-12;
        let keep = 1.0 - eps;
        for i in 0..d {
            for j in 0..d {
                m_cert[i * d + j] *= keep;
                if i == j {
                    m_cert[i * d + j] += eps;
                }
            }
        }
    }
    let (cert_vals, _) = symmetric_eigen(&m_cert, d);
    let cert_min_eig = *cert_vals.last().unwrap_or(&0.0);
    let mut sdp_val = 0.0;
    for idx in 0..(d * d) {
        sdp_val += w[idx] * m_cert[idx];
    }
    (m_cert, sdp_val, cert_min_eig)
}

#[derive(Clone, Debug)]
pub struct SosInstanceResult {
    pub bits: usize,
    pub kind: String,
    pub potential: String,
    pub degree: usize,
    pub walsh_frac_deg: f64,
    pub true_ground_energy: f64,
    pub sdp_value: f64,
    pub relaxation_gap: f64,
    pub min_eig_cert: f64,
    pub top_eig_overlap: f64,
    pub spectral_sign_hit: bool,
    pub gw_hits: usize,
    pub gw_draws: usize,
    pub gw_hit_rate: f64,
    pub null_guess_prob: f64,
}

/// Evaluate top-eigenvector overlap and Goemans-Williamson random-hyperplane rounding
/// on the (b+1)x(b+1) spin block of a certified PSD moment matrix.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_moment_rounding(
    bits: usize,
    kind: &str,
    potential: &str,
    degree: usize,
    walsh_frac_deg: f64,
    m_full: &[f64],
    d_full: usize,
    sdp_value: f64,
    min_eig_cert: f64,
    true_ground_energy: f64,
    k_star: usize,
    is_solution: &[bool],
    gw_draws: usize,
    rng: &mut SplitMix64,
) -> SosInstanceResult {
    let b1 = bits + 1;
    let mut m_block = vec![0.0; b1 * b1];
    for i in 0..b1 {
        for j in 0..b1 {
            m_block[i * b1 + j] = m_full[i * d_full + j];
        }
    }
    let (vals, vecs) = symmetric_eigen(&m_block, b1);

    // Top-eigenvector overlap |<v_1[1..], s*>| / (||v_1[1..]|| * sqrt(b))
    let mut dot = 0.0;
    let mut vnorm_sq = 0.0;
    for j in 0..bits {
        let vj = vecs[(j + 1) * b1];
        let sj = if ((k_star >> j) & 1) == 1 { 1.0 } else { -1.0 };
        dot += vj * sj;
        vnorm_sq += vj * vj;
    }
    let top_eig_overlap = if vnorm_sq > 1e-24 {
        dot.abs() / (vnorm_sq.sqrt() * (bits as f64).sqrt())
    } else {
        0.0
    };

    // Direct spectral sign rounding from top eigenvector anchored by v_1[0].
    let v0_sign = if vecs[0] >= 0.0 { 1.0 } else { -1.0 };
    let mut k_spec = 0usize;
    for j in 0..bits {
        if vecs[(j + 1) * b1] * v0_sign >= 0.0 {
            k_spec |= 1usize << j;
        }
    }
    let spectral_sign_hit = is_solution[k_spec];

    // Cholesky/Spectral Gram factor V (b1 x b1): M_block = V V^T.
    let mut v_fac = vec![0.0; b1 * b1];
    for col in 0..b1 {
        let s = vals[col].max(0.0).sqrt();
        for row in 0..b1 {
            v_fac[row * b1 + col] = vecs[row * b1 + col] * s;
        }
    }

    // Goemans-Williamson random-hyperplane rounding.
    let mut gw_hits = 0usize;
    let mut g = vec![0.0; b1];
    for _ in 0..gw_draws {
        let mut idx = 0;
        while idx < b1 {
            let (n1, n2) = rng.next_normal_pair();
            g[idx] = n1;
            if idx + 1 < b1 {
                g[idx + 1] = n2;
            }
            idx += 2;
        }
        let mut d0 = 0.0;
        for c in 0..b1 {
            d0 += v_fac[c] * g[c];
        }
        let s0 = if d0 >= 0.0 { 1.0 } else { -1.0 };
        let mut k_hat = 0usize;
        for j in 0..bits {
            let mut dj = 0.0;
            let row_off = (j + 1) * b1;
            for c in 0..b1 {
                dj += v_fac[row_off + c] * g[c];
            }
            if dj * s0 >= 0.0 {
                k_hat |= 1usize << j;
            }
        }
        if is_solution[k_hat] {
            gw_hits += 1;
        }
    }

    let sol_count = is_solution.iter().filter(|&&b| b).count();
    let null_guess_prob = (sol_count as f64) / ((1usize << bits) as f64);

    SosInstanceResult {
        bits,
        kind: kind.to_string(),
        potential: potential.to_string(),
        degree,
        walsh_frac_deg,
        true_ground_energy,
        sdp_value,
        relaxation_gap: true_ground_energy - sdp_value,
        min_eig_cert,
        top_eig_overlap,
        spectral_sign_hit,
        gw_hits,
        gw_draws,
        gw_hit_rate: (gw_hits as f64) / (gw_draws as f64),
        null_guess_prob,
    }
}

/// Build exact spin-basis Walsh coefficients for planted Ising ferromagnet around k_star.
pub fn planted_ising_walsh(bits: usize, k_star: usize) -> (Vec<f64>, f64) {
    let n = 1usize << bits;
    let mut f_hat = vec![0.0; n];
    let bf = bits as f64;
    // H(s) = -(1/b)*(s^T s*)^2 - 2*(s^T s*) + 3b
    //      = (3b - 1) - sum_i (2 s*_i) s_i - sum_{i<j} (2/b s*_i s*_j) s_i s_j
    f_hat[0] = 3.0 * bf - 1.0;
    for i in 0..bits {
        let si = if ((k_star >> i) & 1) == 1 { 1.0 } else { -1.0 };
        f_hat[1usize << i] = -2.0 * si;
        for j in (i + 1)..bits {
            let sj = if ((k_star >> j) & 1) == 1 { 1.0 } else { -1.0 };
            f_hat[(1usize << i) | (1usize << j)] = -(2.0 / bf) * si * sj;
        }
    }
    (f_hat, 0.0)
}

/// Build exact spin-basis Walsh coefficients for a planted dense bipartite Max-Cut graph.
pub fn planted_maxcut_walsh(bits: usize, k_star: usize, rng: &mut SplitMix64) -> (Vec<f64>, f64) {
    let n = 1usize << bits;
    let mut f_hat = vec![0.0; n];
    // Minimize H(s) = sum_{(i,j) in E} w_ij * s_i * s_j - 2 * s*_0 * s_0 + const
    // where every edge connects opposite sides of the planted cut (s*_i * s*_j = -1),
    // plus a small ferromagnetic star on same-side pairs with weight -0.5 so the
    // bipartite cut is strictly unique even if k_star is all-0 or all-1.
    let mut edge_sum = 0.0;
    for i in 0..bits {
        let si = if ((k_star >> i) & 1) == 1 { 1.0 } else { -1.0 };
        for j in (i + 1)..bits {
            let sj = if ((k_star >> j) & 1) == 1 { 1.0 } else { -1.0 };
            if si * sj < 0.0 {
                let w = 1.0 + 0.25 * rng.next_f64();
                f_hat[(1usize << i) | (1usize << j)] = w;
                edge_sum += w;
            } else {
                let w = 0.5;
                f_hat[(1usize << i) | (1usize << j)] = -w;
                edge_sum += w;
            }
        }
    }
    let s0 = if (k_star & 1) == 1 { 1.0 } else { -1.0 };
    f_hat[1usize] = -2.0 * s0;
    f_hat[0] = edge_sum + 2.0;
    (f_hat, 0.0)
}

// ============================================================================
// 8. Panel 3 Live Solvers (SD, SA, 8-Replica PT, W=16 Cycle-Free Pollard Rho)
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub enum LivePotential {
    L1TorusX,
    HammingX,
}

#[derive(Clone, Debug)]
pub struct SolverOutcome {
    pub solved: bool,
    pub verified: bool,
    pub evals: u64,
    pub recovered_k: u64,
}

struct BitFlipOracle<'a> {
    curve: &'a Curve,
    bits: usize,
    pow2_pos: Vec<Point>,
    pow2_neg: Vec<Point>,
    x_q: u64,
    potential: LivePotential,
    evals: u64,
}

impl<'a> BitFlipOracle<'a> {
    fn new(curve: &'a Curve, bits: usize, x_q: u64, potential: LivePotential) -> Self {
        let mut pow2_pos = Vec::with_capacity(bits);
        let mut pow2_neg = Vec::with_capacity(bits);
        let mut cur = curve.gen;
        for _ in 0..bits {
            pow2_pos.push(cur);
            pow2_neg.push(curve.neg(cur));
            cur = curve.double(cur);
        }
        Self {
            curve,
            bits,
            pow2_pos,
            pow2_neg,
            x_q,
            potential,
            evals: 0,
        }
    }

    #[inline]
    fn energy(&self, pt: Point) -> f64 {
        match self.potential {
            LivePotential::L1TorusX => eval_l1_torus_x(pt, self.x_q, self.curve.p),
            LivePotential::HammingX => eval_hamming_x(pt, self.x_q, self.bits),
        }
    }

    #[inline]
    fn is_hit(&self, pt: Point) -> bool {
        match pt {
            Point::Aff(x, _) => x == self.x_q,
            Point::Inf => false,
        }
    }

    #[inline]
    fn flip(&mut self, k: u64, pt: Point, j: usize) -> (u64, Point) {
        self.evals += 1;
        let bit = 1u64 << j;
        if (k & bit) == 0 {
            (k | bit, self.curve.add(pt, self.pow2_pos[j]))
        } else {
            (k & !bit, self.curve.add(pt, self.pow2_neg[j]))
        }
    }

    fn eval_fresh(&mut self, k: u64) -> Point {
        let mut pt = Point::Inf;
        let mut m = k;
        let mut j = 0usize;
        while m > 0 {
            if (m & 1) == 1 {
                pt = self.curve.add(pt, self.pow2_pos[j]);
                self.evals += 1;
            }
            m >>= 1;
            j += 1;
        }
        pt
    }

    fn verify_solution(&self, k: u64, q: Point) -> bool {
        let pt = self.curve.scalar_mul(k, self.curve.gen);
        pt == q || pt == self.curve.neg(q)
    }
}

pub fn solve_steepest_descent_ec(
    curve: &Curve,
    bits: usize,
    q: Point,
    potential: LivePotential,
    max_evals: u64,
    rng: &mut SplitMix64,
) -> SolverOutcome {
    let x_q = match q {
        Point::Aff(x, _) => x,
        Point::Inf => panic!("target Q cannot be Inf"),
    };
    let mut oracle = BitFlipOracle::new(curve, bits, x_q, potential);
    let mask = (1u64 << bits) - 1;
    while oracle.evals < max_evals {
        let mut k = 1 + rng.gen_range(mask);
        let mut pt = oracle.eval_fresh(k);
        if oracle.is_hit(pt) {
            return SolverOutcome {
                solved: true,
                verified: oracle.verify_solution(k, q),
                evals: oracle.evals,
                recovered_k: k,
            };
        }
        let mut e_cur = oracle.energy(pt);
        loop {
            if oracle.evals >= max_evals {
                break;
            }
            let mut best_e = e_cur;
            let mut best_k = k;
            let mut best_pt = pt;
            let mut improved = false;
            for j in 0..bits {
                let (nk, npt) = oracle.flip(k, pt, j);
                if oracle.is_hit(npt) {
                    return SolverOutcome {
                        solved: true,
                        verified: oracle.verify_solution(nk, q),
                        evals: oracle.evals,
                        recovered_k: nk,
                    };
                }
                let ne = oracle.energy(npt);
                if ne < best_e {
                    best_e = ne;
                    best_k = nk;
                    best_pt = npt;
                    improved = true;
                }
                if oracle.evals >= max_evals {
                    break;
                }
            }
            if !improved {
                break;
            }
            k = best_k;
            pt = best_pt;
            e_cur = best_e;
        }
    }
    SolverOutcome {
        solved: false,
        verified: false,
        evals: oracle.evals,
        recovered_k: 0,
    }
}

#[allow(clippy::too_many_arguments)]
pub fn solve_simulated_annealing_ec(
    curve: &Curve,
    bits: usize,
    q: Point,
    potential: LivePotential,
    cycle_len: usize,
    t_init: f64,
    t_min: f64,
    max_evals: u64,
    rng: &mut SplitMix64,
) -> SolverOutcome {
    let x_q = match q {
        Point::Aff(x, _) => x,
        Point::Inf => panic!("target Q cannot be Inf"),
    };
    let mut oracle = BitFlipOracle::new(curve, bits, x_q, potential);
    let mask = (1u64 << bits) - 1;
    let alpha = (t_min / t_init).powf(1.0 / (cycle_len.max(1) as f64));

    while oracle.evals < max_evals {
        let mut k = 1 + rng.gen_range(mask);
        let mut pt = oracle.eval_fresh(k);
        if oracle.is_hit(pt) {
            return SolverOutcome {
                solved: true,
                verified: oracle.verify_solution(k, q),
                evals: oracle.evals,
                recovered_k: k,
            };
        }
        let mut e_cur = oracle.energy(pt);
        let mut temp = t_init;
        for _ in 0..cycle_len {
            if oracle.evals >= max_evals {
                break;
            }
            let j = rng.gen_range(bits as u64) as usize;
            let (nk, npt) = oracle.flip(k, pt, j);
            if oracle.is_hit(npt) {
                return SolverOutcome {
                    solved: true,
                    verified: oracle.verify_solution(nk, q),
                    evals: oracle.evals,
                    recovered_k: nk,
                };
            }
            let ne = oracle.energy(npt);
            let de = ne - e_cur;
            if de <= 0.0 || rng.next_f64() < (-de / temp).exp() {
                k = nk;
                pt = npt;
                e_cur = ne;
            }
            temp *= alpha;
        }
    }
    SolverOutcome {
        solved: false,
        verified: false,
        evals: oracle.evals,
        recovered_k: 0,
    }
}

#[allow(clippy::too_many_arguments)]
pub fn solve_parallel_tempering_ec(
    curve: &Curve,
    bits: usize,
    q: Point,
    potential: LivePotential,
    n_replicas: usize,
    t_min: f64,
    t_max: f64,
    swap_interval: usize,
    max_evals: u64,
    rng: &mut SplitMix64,
) -> SolverOutcome {
    let x_q = match q {
        Point::Aff(x, _) => x,
        Point::Inf => panic!("target Q cannot be Inf"),
    };
    let mut oracle = BitFlipOracle::new(curve, bits, x_q, potential);
    let mask = (1u64 << bits) - 1;
    let mut betas = Vec::with_capacity(n_replicas);
    for r in 0..n_replicas {
        let frac = if n_replicas > 1 {
            (r as f64) / ((n_replicas - 1) as f64)
        } else {
            0.0
        };
        let t_r = t_min * (t_max / t_min).powf(frac);
        betas.push(1.0 / t_r);
    }

    let mut ks = vec![0u64; n_replicas];
    let mut pts = vec![Point::Inf; n_replicas];
    let mut es = vec![0.0f64; n_replicas];
    for r in 0..n_replicas {
        ks[r] = 1 + rng.gen_range(mask);
        pts[r] = oracle.eval_fresh(ks[r]);
        if oracle.is_hit(pts[r]) {
            return SolverOutcome {
                solved: true,
                verified: oracle.verify_solution(ks[r], q),
                evals: oracle.evals,
                recovered_k: ks[r],
            };
        }
        es[r] = oracle.energy(pts[r]);
    }

    let mut sweep = 0usize;
    while oracle.evals < max_evals {
        for r in 0..n_replicas {
            if oracle.evals >= max_evals {
                break;
            }
            let j = rng.gen_range(bits as u64) as usize;
            let (nk, npt) = oracle.flip(ks[r], pts[r], j);
            if oracle.is_hit(npt) {
                return SolverOutcome {
                    solved: true,
                    verified: oracle.verify_solution(nk, q),
                    evals: oracle.evals,
                    recovered_k: nk,
                };
            }
            let ne = oracle.energy(npt);
            let de = ne - es[r];
            if de <= 0.0 || rng.next_f64() < (-betas[r] * de).exp() {
                ks[r] = nk;
                pts[r] = npt;
                es[r] = ne;
            }
        }
        sweep += 1;
        if sweep.is_multiple_of(swap_interval) {
            let parity = (sweep / swap_interval) & 1;
            let mut r = parity;
            while r + 1 < n_replicas {
                let delta = (betas[r] - betas[r + 1]) * (es[r] - es[r + 1]);
                if delta >= 0.0 || rng.next_f64() < delta.exp() {
                    ks.swap(r, r + 1);
                    pts.swap(r, r + 1);
                    es.swap(r, r + 1);
                }
                r += 2;
            }
        }
    }
    SolverOutcome {
        solved: false,
        verified: false,
        evals: oracle.evals,
        recovered_k: 0,
    }
}

/// Positive-control live solvers (SD, SA, 8-replica PT) on any scalar energy function E(k).
pub fn solve_positive_control_solvers<F>(
    bits: usize,
    k_star: u64,
    energy_fn: F,
    max_evals: u64,
    rng: &mut SplitMix64,
) -> (SolverOutcome, SolverOutcome, SolverOutcome)
where
    F: Fn(u64) -> f64,
{
    let mask = (1u64 << bits) - 1;

    // 1. Steepest descent
    let sd = {
        let mut evals = 0u64;
        let mut solved = false;
        let mut rec = 0u64;
        let mut k = 1 + rng.gen_range(mask);
        let mut e_cur = energy_fn(k);
        evals += 1;
        if k == k_star {
            solved = true;
            rec = k;
        }
        while !solved && evals < max_evals {
            let mut best_e = e_cur;
            let mut best_k = k;
            let mut improved = false;
            for j in 0..bits {
                let nk = k ^ (1u64 << j);
                let ne = energy_fn(nk);
                evals += 1;
                if nk == k_star {
                    solved = true;
                    rec = nk;
                    break;
                }
                if ne < best_e {
                    best_e = ne;
                    best_k = nk;
                    improved = true;
                }
            }
            if solved || !improved {
                break;
            }
            k = best_k;
            e_cur = best_e;
        }
        SolverOutcome {
            solved,
            verified: solved && rec == k_star,
            evals,
            recovered_k: rec,
        }
    };

    // 2. Simulated Annealing (identical geometric schedule)
    let sa = {
        let mut evals = 0u64;
        let mut solved = false;
        let mut rec = 0u64;
        let cycle_len = 16 * bits;
        let t_init = 0.5f64;
        let t_min = 0.005f64;
        let alpha = (t_min / t_init).powf(1.0 / (cycle_len as f64));
        while !solved && evals < max_evals {
            let mut k = 1 + rng.gen_range(mask);
            let mut e_cur = energy_fn(k);
            evals += 1;
            if k == k_star {
                solved = true;
                rec = k;
                break;
            }
            let mut temp = t_init;
            for _ in 0..cycle_len {
                if evals >= max_evals {
                    break;
                }
                let j = rng.gen_range(bits as u64) as usize;
                let nk = k ^ (1u64 << j);
                let ne = energy_fn(nk);
                evals += 1;
                if nk == k_star {
                    solved = true;
                    rec = nk;
                    break;
                }
                let de = ne - e_cur;
                if de <= 0.0 || rng.next_f64() < (-de / temp).exp() {
                    k = nk;
                    e_cur = ne;
                }
                temp *= alpha;
            }
        }
        SolverOutcome {
            solved,
            verified: solved && rec == k_star,
            evals,
            recovered_k: rec,
        }
    };

    // 3. 8-Replica Parallel Tempering
    let pt = {
        let n_rep = 8usize;
        let mut evals = 0u64;
        let mut solved = false;
        let mut rec = 0u64;
        let t_min = 0.01f64;
        let t_max = 1.0f64;
        let betas: Vec<f64> = (0..n_rep)
            .map(|r| 1.0 / (t_min * (t_max / t_min).powf((r as f64) / ((n_rep - 1) as f64))))
            .collect();
        let mut ks = vec![0u64; n_rep];
        let mut es = vec![0.0f64; n_rep];
        for r in 0..n_rep {
            ks[r] = 1 + rng.gen_range(mask);
            es[r] = energy_fn(ks[r]);
            evals += 1;
            if ks[r] == k_star {
                solved = true;
                rec = ks[r];
                break;
            }
        }
        let mut sweep = 0usize;
        while !solved && evals < max_evals {
            for r in 0..n_rep {
                if evals >= max_evals {
                    break;
                }
                let j = rng.gen_range(bits as u64) as usize;
                let nk = ks[r] ^ (1u64 << j);
                let ne = energy_fn(nk);
                evals += 1;
                if nk == k_star {
                    solved = true;
                    rec = nk;
                    break;
                }
                let de = ne - es[r];
                if de <= 0.0 || rng.next_f64() < (-betas[r] * de).exp() {
                    ks[r] = nk;
                    es[r] = ne;
                }
            }
            sweep += 1;
            if sweep.is_multiple_of(4) {
                let parity = (sweep / 4) & 1;
                let mut r = parity;
                while r + 1 < n_rep {
                    let delta = (betas[r] - betas[r + 1]) * (es[r] - es[r + 1]);
                    if delta >= 0.0 || rng.next_f64() < delta.exp() {
                        ks.swap(r, r + 1);
                        es.swap(r, r + 1);
                    }
                    r += 2;
                }
            }
        }
        SolverOutcome {
            solved,
            verified: solved && rec == k_star,
            evals,
            recovered_k: rec,
        }
    };

    (sd, sa, pt)
}

/// Matched W = 16 cycle-free Pollard rho with Brent cycle detection and deterministic restarts.
pub fn solve_pollard_rho_w16(curve: &Curve, q: Point, rng: &mut SplitMix64) -> (SolverOutcome, usize) {
    let n = curve.order;
    const W: usize = 16;
    let mut total_ops = 0u64;

    for restart in 0..32usize {
        let mut step_a = [0u64; W];
        let mut step_b = [0u64; W];
        let mut step_pt = [Point::Inf; W];
        for w in 0..W {
            let a = 1 + rng.gen_range(n - 1);
            let b = 1 + rng.gen_range(n - 1);
            step_a[w] = a;
            step_b[w] = b;
            let ap = curve.scalar_mul(a, curve.gen);
            let bq = curve.scalar_mul(b, q);
            step_pt[w] = curve.add(ap, bq);
            total_ops += 2; // amortized table setup
        }

        let step = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0usize,
                Point::Aff(x, _) => (x as usize) & (W - 1),
            };
            let npt = curve.add(pt, step_pt[idx]);
            let na = mod_add(a, step_a[idx], n);
            let nb = mod_add(b, step_b[idx], n);
            (npt, na, nb)
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(curve.scalar_mul(a0, curve.gen), curve.scalar_mul(b0, q));

        let mut tort_p = p0;
        let mut tort_a = a0;
        let mut tort_b = b0;

        let (mut hare_p, mut hare_a, mut hare_b) = step(p0, a0, b0);
        total_ops += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let cap = (20.0 * (n as f64).sqrt()).ceil() as u64 + 1000;

        while tort_p != hare_p && total_ops < cap {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let next = step(hare_p, hare_a, hare_b);
            hare_p = next.0;
            hare_a = next.1;
            hare_b = next.2;
            lam += 1;
            total_ops += 1;
        }

        if tort_p == hare_p {
            let db = mod_sub(tort_b, hare_b, n);
            if db != 0 {
                let da = mod_sub(hare_a, tort_a, n);
                if let Some(inv_db) = mod_inv(db, n) {
                    let k_rec = mod_mul(da, inv_db, n);
                    let ok = curve.scalar_mul(k_rec, curve.gen) == q;
                    if ok {
                        return (
                            SolverOutcome {
                                solved: true,
                                verified: true,
                                evals: total_ops,
                                recovered_k: k_rec,
                            },
                            restart,
                        );
                    }
                }
            }
        }
    }

    (
        SolverOutcome {
            solved: false,
            verified: false,
            evals: total_ops,
            recovered_k: 0,
        },
        32,
    )
}

/// Ordinary least squares slope of (xs, ys).
pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    if den > 1e-30 {
        num / den
    } else {
        0.0
    }
}

// ============================================================================
// 9. Unit Tests (< 3 s in --release)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_curve_group_law_and_semaev_s3() {
        let mut rng = SplitMix64::new(42);
        let c = generate_prime_order_curve(10, false, &mut rng);
        assert!(c.order > (1u64 << 10));
        assert!(is_prime(c.order));
        assert_eq!(c.scalar_mul(c.order, c.gen), Point::Inf);
        for k1 in 1u64..15 {
            for k2 in 1u64..15 {
                let p1 = c.scalar_mul(k1, c.gen);
                let p2 = c.scalar_mul(k2, c.gen);
                let psum = c.add(p1, p2);
                let pdiff = c.add(p1, c.neg(p2));
                if let (Point::Aff(x1, _), Point::Aff(x2, _)) = (p1, p2) {
                    if let Point::Aff(x3, _) = psum {
                        assert_eq!(c.semaev_s3(x1, x2, x3), 0);
                    }
                    if let Point::Aff(x4, _) = pdiff {
                        assert_eq!(c.semaev_s3(x1, x2, x4), 0);
                    }
                }
            }
        }
    }

    #[test]
    fn test_anomalous_smart_lift_exact() {
        let mut rng = SplitMix64::new(1337);
        let anom = generate_anomalous_curve(8, &mut rng);
        assert_eq!(anom.curve.order, anom.curve.p);
        let mut cur = Point::Inf;
        for k in 0..anom.curve.p {
            assert_eq!(anom.psi(cur), k);
            cur = anom.curve.add(cur, anom.curve.gen);
        }
        assert_eq!(cur, Point::Inf);
    }

    #[test]
    fn test_fwht_spin_parseval_and_reconstruction() {
        let bits = 8;
        let n = 1usize << bits;
        let mut rng = SplitMix64::new(99);
        let orig: Vec<f64> = (0..n).map(|_| rng.next_f64() * 2.0 - 1.0).collect();
        let mut coeffs = orig.clone();
        fwht_spin(&mut coeffs, bits);
        let lhs: f64 = coeffs.iter().map(|c| c * c).sum();
        let rhs: f64 = orig.iter().map(|v| v * v).sum::<f64>() / (n as f64);
        assert!((lhs - rhs).abs() < 1e-12);

        for k in [0usize, 1, 17, 145, 255] {
            let mut recon = 0.0;
            for (mask, &c) in coeffs.iter().enumerate() {
                let mut prod = 1.0;
                for j in 0..bits {
                    if ((mask >> j) & 1) == 1 {
                        prod *= if ((k >> j) & 1) == 1 { 1.0 } else { -1.0 };
                    }
                }
                recon += c * prod;
            }
            assert!((recon - orig[k]).abs() < 1e-11);
        }
    }

    #[test]
    fn test_eigensolver_matches_jacobi() {
        let n = 14;
        let mut rng = SplitMix64::new(777);
        let mut a = vec![0.0; n * n];
        for i in 0..n {
            for j in i..n {
                let v = rng.next_f64() * 2.0 - 1.0;
                a[i * n + j] = v;
                a[j * n + i] = v;
            }
        }
        let (vals1, vecs1) = symmetric_eigen(&a, n);
        let (vals2, vecs2) = jacobi_eigen(&a, n);
        assert!(eigen_max_residual(&a, &vals1, &vecs1, n) < 1e-11);
        assert!(eigen_max_residual(&a, &vals2, &vecs2, n) < 1e-11);
        for i in 0..n {
            assert!((vals1[i] - vals2[i]).abs() < 1e-10);
        }
    }

    #[test]
    fn test_panel1_positive_controls_unimodal() {
        let bits = 10;
        let n = 1usize << bits;
        let mut rng = SplitMix64::new(2026);
        let anom = generate_anomalous_curve(bits, &mut rng);
        let k_star = 371usize;
        let mut energies = vec![0.0; n];
        let mut is_sol = vec![false; n];
        is_sol[k_star] = true;
        let mut cur = Point::Inf;
        let psi_q = anom.psi(anom.curve.scalar_mul(k_star as u64, anom.curve.gen));
        for e in &mut energies {
            let pk = anom.psi(cur);
            *e = ((pk ^ psi_q).count_ones() as f64) / (bits as f64);
            cur = anom.curve.add(cur, anom.curve.gen);
        }
        let st = analyze_landscape_exhaustive(
            bits,
            0,
            "anomalous",
            "anomalous_psi_hamming",
            anom.curve.p,
            anom.curve.order,
            &energies,
            &is_sol,
        );
        assert_eq!(st.strict_local_minima as usize, 1);
        assert!((st.rho_1 - 0.80).abs() < 1e-9);
        assert!((st.basin_fraction - 1.0).abs() < 1e-12);
        assert!(st.max_sd_steps <= bits);

        let qubo_e: Vec<f64> = (0..n).map(|k| eval_convex_qubo(k, k_star, bits)).collect();
        let qst = analyze_landscape_exhaustive(
            bits,
            0,
            "convex_qubo_ctrl",
            "convex_qubo_ctrl",
            0,
            n as u64,
            &qubo_e,
            &is_sol,
        );
        assert_eq!(qst.strict_local_minima as usize, 1);
        assert!((qst.basin_fraction - 1.0).abs() < 1e-12);
        assert!(qst.max_sd_steps <= bits);
    }

    #[test]
    fn test_panel2_planted_controls_exact_gw_recovery() {
        let bits = 8;
        let n = 1usize << bits;
        let k_star = 173usize;
        let mut is_sol = vec![false; n];
        is_sol[k_star] = true;
        let mut rng = SplitMix64::new(555);
        let ms2 = build_moment_structure(bits, 1);

        let (fh_ising, e0) = planted_ising_walsh(bits, k_star);
        let w2 = build_lasserre_objective(&ms2, &fh_ising);
        let (m2, sdp_val, min_eig) = solve_lasserre_sdp(&ms2, &w2, 400);
        assert!(min_eig >= -1e-9);
        let res = evaluate_moment_rounding(
            bits,
            "planted_ising_ferromagnet",
            "ising",
            2,
            1.0,
            &m2,
            ms2.dim,
            sdp_val,
            min_eig,
            e0,
            k_star,
            &is_sol,
            128,
            &mut rng,
        );
        assert!(res.top_eig_overlap > 0.99);
        assert!(res.gw_hit_rate > 0.98);

        let (fh_mc, e0_mc) = planted_maxcut_walsh(bits, k_star, &mut rng);
        let w2_mc = build_lasserre_objective(&ms2, &fh_mc);
        let (m2_mc, sdp_mc, min_eig_mc) = solve_lasserre_sdp(&ms2, &w2_mc, 400);
        assert!(min_eig_mc >= -1e-9);
        let res_mc = evaluate_moment_rounding(
            bits,
            "planted_maxcut_ctrl",
            "maxcut",
            2,
            1.0,
            &m2_mc,
            ms2.dim,
            sdp_mc,
            min_eig_mc,
            e0_mc,
            k_star,
            &is_sol,
            128,
            &mut rng,
        );
        assert!(res_mc.top_eig_overlap > 0.99);
        assert!(res_mc.gw_hit_rate > 0.98);
    }

    #[test]
    fn test_panel3_pollard_rho_and_bitflip_oracle() {
        let mut rng = SplitMix64::new(31415);
        let c = generate_prime_order_curve(12, false, &mut rng);
        let k_star = 1 + rng.gen_range((1u64 << 12) - 1);
        let q = c.scalar_mul(k_star, c.gen);
        let (out, _restarts) = solve_pollard_rho_w16(&c, q, &mut rng);
        assert!(out.solved && out.verified);
        assert_eq!(out.recovered_k, k_star);

        // Verify incremental bit-flip oracle matches scalar_mul exactly.
        let x_q = match q {
            Point::Aff(x, _) => x,
            Point::Inf => unreachable!(),
        };
        let mut oracle = BitFlipOracle::new(&c, 12, x_q, LivePotential::L1TorusX);
        let mut k = 1234u64;
        let mut pt = oracle.eval_fresh(k);
        assert_eq!(pt, c.scalar_mul(k, c.gen));
        for j in 0..12 {
            let (nk, npt) = oracle.flip(k, pt, j);
            assert_eq!(npt, c.scalar_mul(nk, c.gen));
            k = nk;
            pt = npt;
        }
    }
}
