#![forbid(unsafe_code)]

//! Wave 106C (`PRIME-HECKE-OPERATORS-MODULAR-CORRESPONDENCE-T_ELL-EC-WALL-20261225`):
//! Zero-dependency exact arithmetic library for:
//! - Panel 1A: Cremona E/Q Frobenius traces, Hecke q-expansions, T_ell eigenform & commutativity
//! - Panel 1B: Supersingular j-invariants over F_{p^2}, Velu 2/3-isogeny graphs, Brandt matrices B(2), B(3)
//! - Panel 2A/3A/3B: Exact F_p[x] polynomial arithmetic, Cantor-Zassenhaus factorization,
//!   division polynomials psi_ell(x), Kohel-Velu rational ell-isogenies and exact duals hat(phi)
//! - Panel 2B/4: Raw, negation-only, CM 6-orbit, and W=16 negation Pollard rho solvers
//! - Statistical probes: ROC-AUC(LSB(k)), Miller-Madow MI_bc, B-smoothness, Welch/Stouffer Z, OLS.

use std::collections::{BTreeMap, HashMap, VecDeque};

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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }
}

// ============================================================================
// 2. Modular Arithmetic over F_p (u64 modulus < 2^62)
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(p)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    let a = a % p;
    let b = b % p;
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

#[inline]
pub fn mod_neg(a: u64, p: u64) -> u64 {
    let a = a % p;
    if a == 0 { 0 } else { p - a }
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    if p == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(p);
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
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += i128::from(p);
    }
    Some(t as u64)
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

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
    while d & 1 == 0 {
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
        let mut comp = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let v = mod_pow(a, (p - 1) / 2, p);
    if v == 1 { 1 } else { -1 }
}

pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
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

pub fn smallest_non_residue(p: u64) -> u64 {
    if p % 4 == 3 {
        return p - 1;
    }
    let mut u = 2u64;
    while legendre_symbol(u, p) != -1 {
        u += 1;
    }
    u
}

pub fn is_b_smooth(mut n: u64, b: u64) -> bool {
    if n <= 1 {
        return true;
    }
    let mut d = 2u64;
    while d <= b && d * d <= n {
        while n.is_multiple_of(d) {
            n /= d;
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    n <= b
}

// ============================================================================
// 3. Quadratic Extension Field F_{p^2} = F_p[i] / (i^2 - u)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct Fp2Ctx {
    pub p: u64,
    pub u: u64,
}

impl Fp2Ctx {
    pub fn new(p: u64) -> Self {
        Self {
            p,
            u: smallest_non_residue(p),
        }
    }

    pub fn zero(&self) -> Fp2 {
        Fp2 { c0: 0, c1: 0 }
    }

    pub fn one(&self) -> Fp2 {
        Fp2 { c0: 1, c1: 0 }
    }

    pub fn from_fp(&self, x: u64) -> Fp2 {
        Fp2 {
            c0: x % self.p,
            c1: 0,
        }
    }

    pub fn add(&self, a: Fp2, b: Fp2) -> Fp2 {
        Fp2 {
            c0: mod_add(a.c0, b.c0, self.p),
            c1: mod_add(a.c1, b.c1, self.p),
        }
    }

    pub fn sub(&self, a: Fp2, b: Fp2) -> Fp2 {
        Fp2 {
            c0: mod_sub(a.c0, b.c0, self.p),
            c1: mod_sub(a.c1, b.c1, self.p),
        }
    }

    pub fn neg(&self, a: Fp2) -> Fp2 {
        Fp2 {
            c0: mod_neg(a.c0, self.p),
            c1: mod_neg(a.c1, self.p),
        }
    }

    pub fn mul(&self, a: Fp2, b: Fp2) -> Fp2 {
        let ac = mod_mul(a.c0, b.c0, self.p);
        let bd = mod_mul(a.c1, b.c1, self.p);
        let ad = mod_mul(a.c0, b.c1, self.p);
        let bc = mod_mul(a.c1, b.c0, self.p);
        Fp2 {
            c0: mod_add(ac, mod_mul(self.u, bd, self.p), self.p),
            c1: mod_add(ad, bc, self.p),
        }
    }

    pub fn scale(&self, a: Fp2, s: u64) -> Fp2 {
        let s = s % self.p;
        Fp2 {
            c0: mod_mul(a.c0, s, self.p),
            c1: mod_mul(a.c1, s, self.p),
        }
    }

    pub fn inv(&self, a: Fp2) -> Option<Fp2> {
        let norm = mod_sub(
            mod_mul(a.c0, a.c0, self.p),
            mod_mul(self.u, mod_mul(a.c1, a.c1, self.p), self.p),
            self.p,
        );
        let ninv = mod_inv(norm, self.p)?;
        Some(Fp2 {
            c0: mod_mul(a.c0, ninv, self.p),
            c1: mod_mul(mod_neg(a.c1, self.p), ninv, self.p),
        })
    }

    pub fn pow(&self, mut base: Fp2, mut exp: u128) -> Fp2 {
        let mut acc = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        acc
    }

    pub fn j_invariant(&self, a: Fp2, b: Fp2) -> Option<Fp2> {
        let a2 = self.mul(a, a);
        let a3 = self.mul(a2, a);
        let b2 = self.mul(b, b);
        let num = self.scale(a3, 4);
        let den = self.add(num, self.scale(b2, 27));
        let den_inv = self.inv(den)?;
        Some(self.scale(self.mul(num, den_inv), 1728 % self.p))
    }

    /// Curve representative for j-invariant over F_{p^2} together with Aut weight w = |Aut(E)|/2 in {1,2,3}.
    pub fn curve_from_j(&self, j: Fp2) -> (Fp2, Fp2, u64) {
        if j == self.zero() {
            return (self.zero(), self.one(), 3);
        }
        let j1728 = self.from_fp(1728 % self.p);
        if j == j1728 {
            return (self.one(), self.zero(), 2);
        }
        let denom = self.sub(j1728, j);
        let inv = self.inv(denom).expect("j != 1728");
        let t = self.mul(j, inv);
        (self.scale(t, 3), self.scale(t, 2), 1)
    }
}

/// Polynomial over F_{p^2} (low-degree first, normalized).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp2 {
    pub coeffs: Vec<Fp2>,
}

impl PolyFp2 {
    pub fn normalize(mut coeffs: Vec<Fp2>, ctx: Fp2Ctx) -> Self {
        while coeffs.last().copied() == Some(ctx.zero()) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    pub fn degree(&self) -> isize {
        self.coeffs.len() as isize - 1
    }

    pub fn eval(&self, x: Fp2, ctx: Fp2Ctx) -> Fp2 {
        let mut acc = ctx.zero();
        for &c in self.coeffs.iter().rev() {
            acc = ctx.add(ctx.mul(acc, x), c);
        }
        acc
    }

    pub fn make_monic(&self, ctx: Fp2Ctx) -> Self {
        if self.coeffs.is_empty() {
            return self.clone();
        }
        let lc_inv = ctx.inv(*self.coeffs.last().unwrap()).unwrap();
        Self {
            coeffs: self.coeffs.iter().map(|&c| ctx.mul(c, lc_inv)).collect(),
        }
    }

    pub fn mul(&self, other: &Self, ctx: Fp2Ctx) -> Self {
        if self.coeffs.is_empty() || other.coeffs.is_empty() {
            return Self { coeffs: vec![] };
        }
        let mut out = vec![ctx.zero(); self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            for (j, &b) in other.coeffs.iter().enumerate() {
                out[i + j] = ctx.add(out[i + j], ctx.mul(a, b));
            }
        }
        Self::normalize(out, ctx)
    }

    pub fn div_rem(&self, divisor: &Self, ctx: Fp2Ctx) -> (Self, Self) {
        assert!(!divisor.coeffs.is_empty());
        let mut rem = self.coeffs.clone();
        let d_deg = divisor.coeffs.len() - 1;
        let lc_inv = ctx.inv(divisor.coeffs[d_deg]).unwrap();
        if rem.len() <= d_deg {
            return (Self { coeffs: vec![] }, Self::normalize(rem, ctx));
        }
        let mut q = vec![ctx.zero(); rem.len() - d_deg];
        while rem.len() > d_deg {
            let deg_diff = rem.len() - 1 - d_deg;
            let lead = *rem.last().unwrap();
            let factor = ctx.mul(lead, lc_inv);
            q[deg_diff] = factor;
            for (i, &dc) in divisor.coeffs.iter().enumerate() {
                rem[deg_diff + i] = ctx.sub(rem[deg_diff + i], ctx.mul(factor, dc));
            }
            while rem.last().copied() == Some(ctx.zero()) {
                rem.pop();
            }
        }
        (Self::normalize(q, ctx), Self::normalize(rem, ctx))
    }

    pub fn gcd(mut a: Self, mut b: Self, ctx: Fp2Ctx) -> Self {
        while !b.coeffs.is_empty() {
            let (_, r) = a.div_rem(&b, ctx);
            a = b;
            b = r;
        }
        a.make_monic(ctx)
    }

    pub fn pow_mod(&self, mut exp: u128, modulus: &Self, ctx: Fp2Ctx) -> Self {
        let mut acc = Self::normalize(vec![ctx.one()], ctx);
        let mut base = self.div_rem(modulus, ctx).1;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc.mul(&base, ctx).div_rem(modulus, ctx).1;
            }
            base = base.mul(&base, ctx).div_rem(modulus, ctx).1;
            exp >>= 1;
        }
        acc
    }

    /// Find all roots in F_{p^2} of a polynomial that splits into distinct linear factors over F_{p^2}
    /// (with multiplicity handled by repeated division).
    pub fn find_all_roots(&self, ctx: Fp2Ctx, rng: &mut SplitMix64) -> Vec<Fp2> {
        let mut roots = Vec::new();
        let mut work = self.make_monic(ctx);
        // Extract factor x if constant term is zero
        while !work.coeffs.is_empty() && work.coeffs[0] == ctx.zero() {
            roots.push(ctx.zero());
            work.coeffs.remove(0);
        }
        if work.degree() <= 0 {
            return roots;
        }
        let x_poly = Self::normalize(vec![ctx.zero(), ctx.one()], ctx);
        let q = u128::from(ctx.p) * u128::from(ctx.p);
        let xp = x_poly.pow_mod(q, &work, ctx);
        let xp_minus_x = {
            let mut c = xp.coeffs;
            if c.len() < 2 {
                c.resize(2, ctx.zero());
            }
            c[1] = ctx.sub(c[1], ctx.one());
            Self::normalize(c, ctx)
        };
        let mut split_part = Self::gcd(work.clone(), xp_minus_x, ctx);
        let mut stack = vec![split_part.clone()];
        let mut distinct_roots = Vec::new();
        while let Some(f) = stack.pop() {
            let deg = f.degree();
            if deg <= 0 {
                continue;
            }
            if deg == 1 {
                distinct_roots.push(ctx.neg(f.coeffs[0]));
                continue;
            }
            // Cantor-Zassenhaus split over F_{p^2}
            let half = (q - 1) / 2;
            loop {
                let shift = Fp2 {
                    c0: rng.gen_range(ctx.p),
                    c1: rng.gen_range(ctx.p),
                };
                let lin = Self::normalize(vec![shift, ctx.one()], ctx);
                let mut g = lin.pow_mod(half, &f, ctx);
                if g.coeffs.is_empty() {
                    g.coeffs.push(ctx.neg(ctx.one()));
                } else {
                    g.coeffs[0] = ctx.sub(g.coeffs[0], ctx.one());
                }
                let g = Self::normalize(g.coeffs, ctx);
                let d = Self::gcd(f.clone(), g, ctx);
                if d.degree() > 0 && d.degree() < deg {
                    let (q_poly, _) = f.div_rem(&d, ctx);
                    stack.push(d);
                    stack.push(q_poly);
                    break;
                }
            }
        }
        // Check multiplicities in original polynomial
        let _ = &mut split_part;
        for r in distinct_roots {
            let lin = Self::normalize(vec![ctx.neg(r), ctx.one()], ctx);
            while work.degree() > 0 && work.eval(r, ctx) == ctx.zero() {
                roots.push(r);
                let (q_poly, _) = work.div_rem(&lin, ctx);
                work = q_poly;
            }
        }
        roots
    }
}

// ============================================================================
// 4. Panel 1A: Classical Rational Elliptic Curves E/Q & Hecke Operators T_ell
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct CremonaCurve {
    pub label: &'static str,
    pub conductor: u64,
    pub a1: i64,
    pub a2: i64,
    pub a3: i64,
    pub a4: i64,
    pub a6: i64,
}

pub const CREMONA_12: [CremonaCurve; 12] = [
    CremonaCurve { label: "11a1", conductor: 11, a1: 0, a2: -1, a3: 1, a4: -10, a6: -20 },
    CremonaCurve { label: "14a1", conductor: 14, a1: 1, a2: 0, a3: 1, a4: 4, a6: -6 },
    CremonaCurve { label: "15a1", conductor: 15, a1: 1, a2: 1, a3: 1, a4: -10, a6: -10 },
    CremonaCurve { label: "17a1", conductor: 17, a1: 1, a2: -1, a3: 1, a4: -1, a6: -14 },
    CremonaCurve { label: "19a1", conductor: 19, a1: 0, a2: 1, a3: 1, a4: -9, a6: -15 },
    CremonaCurve { label: "20a1", conductor: 20, a1: 0, a2: 1, a3: 0, a4: 4, a6: 4 },
    CremonaCurve { label: "21a1", conductor: 21, a1: 1, a2: 0, a3: 0, a4: -4, a6: -1 },
    CremonaCurve { label: "24a1", conductor: 24, a1: 0, a2: -1, a3: 0, a4: -4, a6: 4 },
    CremonaCurve { label: "26a1", conductor: 26, a1: 1, a2: 0, a3: 1, a4: -5, a6: -8 },
    CremonaCurve { label: "27a1", conductor: 27, a1: 0, a2: 0, a3: 1, a4: 0, a6: -7 },
    CremonaCurve { label: "32a1", conductor: 32, a1: 0, a2: 0, a3: 0, a4: 4, a6: 0 },
    CremonaCurve { label: "37a1", conductor: 37, a1: 0, a2: 0, a3: 1, a4: -1, a6: 0 },
];

pub fn frobenius_trace_minimal(c: &CremonaCurve, p: u64) -> i64 {
    let pi = p as i64;
    let rem = |v: i64| -> i64 { ((v % pi) + pi) % pi };
    let a1 = rem(c.a1);
    let a2 = rem(c.a2);
    let a3 = rem(c.a3);
    let a4 = rem(c.a4);
    let a6 = rem(c.a6);
    let mut pts: i64 = 1; // point at infinity
    for x in 0..pi {
        let rhs = (((x * x) % pi * x) % pi + (a2 * x * x) % pi + (a4 * x) % pi + a6) % pi;
        let b = (a1 * x + a3) % pi;
        for y in 0..pi {
            let lhs = ((y * y) % pi + (b * y) % pi) % pi;
            if lhs == rhs {
                pts += 1;
            }
        }
    }
    pi + 1 - pts
}

/// Build multiplicative Hecke q-expansion a_1..=max_n using exact traces for all primes <= max_prime.
pub fn build_hecke_q_expansion(c: &CremonaCurve, max_prime: u64, max_n: usize) -> (Vec<(u64, i64)>, Vec<i64>) {
    let mut prime_traces = Vec::new();
    let mut trace_map = HashMap::new();
    for p in 2..=max_prime {
        if is_prime_u64(p) {
            let ap = frobenius_trace_minimal(c, p);
            prime_traces.push((p, ap));
            trace_map.insert(p, ap);
        }
    }
    let mut a = vec![0i64; max_n + 1];
    a[1] = 1;
    for (n, slot) in a.iter_mut().enumerate().take(max_n + 1).skip(2) {
        let mut m = n as u64;
        let mut prod = 1i64;
        let mut d = 2u64;
        while d * d <= m {
            if m.is_multiple_of(d) {
                let mut e = 0u32;
                while m.is_multiple_of(d) {
                    m /= d;
                    e += 1;
                }
                if let Some(&ap) = trace_map.get(&d) {
                    prod *= prime_power_an(c.conductor, d, e, ap);
                } else {
                    prod = 0;
                    m = 1;
                    break;
                }
            }
            d = if d == 2 { 3 } else { d + 2 };
        }
        if m > 1 {
            if let Some(&ap) = trace_map.get(&m) {
                prod *= prime_power_an(c.conductor, m, 1, ap);
            } else {
                prod = 0;
            }
        }
        *slot = prod;
    }
    (prime_traces, a)
}

fn prime_power_an(conductor: u64, p: u64, e: u32, ap: i64) -> i64 {
    if e == 0 {
        return 1;
    }
    if conductor.is_multiple_of(p) {
        return ap.pow(e);
    }
    let mut prev2 = 1i64;
    let mut prev1 = ap;
    for _ in 2..=e {
        let cur = ap * prev1 - (p as i64) * prev2;
        prev2 = prev1;
        prev1 = cur;
    }
    prev1
}

/// Apply weight-2 Hecke operator T_ell (for good prime ell not dividing conductor) to q-expansion a[1..].
pub fn apply_hecke_t_ell(a: &[i64], ell: usize, max_out: usize) -> Vec<i64> {
    let mut out = vec![0i64; max_out + 1];
    for (n, slot) in out.iter_mut().enumerate().take(max_out + 1).skip(1) {
        let term1 = a[ell * n];
        let term2 = if n.is_multiple_of(ell) {
            (ell as i64) * a[n / ell]
        } else {
            0
        };
        *slot = term1 + term2;
    }
    out
}

// ============================================================================
// 5. Panel 1B: Supersingular Brandt Matrices B(2), B(3) over F_{p^2}
// ============================================================================

#[derive(Clone, Debug)]
pub struct BrandtResult {
    pub p: u64,
    pub num_ss_j: usize,
    pub mass_num_over_24: u64,
    pub expected_mass_num_over_24: u64,
    pub mass_exact: bool,
    pub b2_row_sums_ok: bool,
    pub b3_row_sums_ok: bool,
    pub b2_detailed_balance_ok: bool,
    pub b3_detailed_balance_ok: bool,
    pub b2_b3_commute: bool,
    pub b2: Vec<Vec<u64>>,
    pub b3: Vec<Vec<u64>>,
}

/// Find an initial supersingular j-invariant over F_{p^2}.
pub fn find_initial_supersingular_j(ctx: Fp2Ctx, rng: &mut SplitMix64) -> Fp2 {
    if ctx.p % 4 == 3 {
        return ctx.from_fp(1728 % ctx.p);
    }
    if ctx.p % 3 == 2 {
        return ctx.zero();
    }
    // General case (e.g. p = 37 == 1 mod 12): find a root of the Hasse invariant polynomial
    // H_p(lambda) = sum_{k=0}^{(p-1)/2} C((p-1)/2, k)^2 lambda^k over F_{p^2}.
    let m = (ctx.p - 1) / 2;
    let mut coeffs = Vec::with_capacity(m as usize + 1);
    let mut binom = 1u64;
    for k in 0..=m {
        if k > 0 {
            binom = mod_mul(binom, m - k + 1, ctx.p);
            binom = mod_mul(binom, mod_inv(k, ctx.p).unwrap(), ctx.p);
        }
        coeffs.push(ctx.from_fp(mod_mul(binom, binom, ctx.p)));
    }
    let hp = PolyFp2::normalize(coeffs, ctx);
    let roots = hp.find_all_roots(ctx, rng);
    assert!(!roots.is_empty(), "Hasse polynomial must have roots over F_{{p^2}}");
    let lam = roots[0];
    // j(E_lambda) = 256 * (lambda^2 - lambda + 1)^3 / (lambda^2 * (lambda - 1)^2)
    let lam2 = ctx.mul(lam, lam);
    let l_minus_1 = ctx.sub(lam, ctx.one());
    let poly = ctx.add(ctx.sub(lam2, lam), ctx.one());
    let num = ctx.scale(ctx.mul(ctx.mul(poly, poly), poly), 256 % ctx.p);
    let den = ctx.mul(lam2, ctx.mul(l_minus_1, l_minus_1));
    ctx.mul(num, ctx.inv(den).unwrap())
}

/// Compute all 3 codomain j-invariants of cyclic 2-isogenies from E: y^2 = x^3 + a x + b over F_{p^2}.
fn velu_2_neighbors_fp2(a: Fp2, b: Fp2, ctx: Fp2Ctx, rng: &mut SplitMix64) -> Vec<Fp2> {
    let f = PolyFp2::normalize(vec![b, a, ctx.zero(), ctx.one()], ctx);
    let roots = f.find_all_roots(ctx, rng);
    assert_eq!(roots.len(), 3, "supersingular 2-torsion must split over F_{{p^2}}");
    let mut out = Vec::with_capacity(3);
    for x0 in roots {
        let t = ctx.add(ctx.scale(ctx.mul(x0, x0), 3), a);
        let w = ctx.mul(x0, t);
        let a_p = ctx.sub(a, ctx.scale(t, 5));
        let b_p = ctx.sub(b, ctx.scale(w, 7));
        out.push(ctx.j_invariant(a_p, b_p).unwrap());
    }
    out
}

/// Compute all 4 codomain j-invariants of cyclic 3-isogenies from E: y^2 = x^3 + a x + b over F_{p^2}.
fn velu_3_neighbors_fp2(a: Fp2, b: Fp2, ctx: Fp2Ctx, rng: &mut SplitMix64) -> Vec<Fp2> {
    // psi_3(x) = 3 x^4 + 6 a x^2 + 12 b x - a^2
    let neg_a2 = ctx.neg(ctx.mul(a, a));
    let c1 = ctx.scale(b, 12);
    let c2 = ctx.scale(a, 6);
    let c4 = ctx.from_fp(3);
    let psi3 = PolyFp2::normalize(vec![neg_a2, c1, c2, ctx.zero(), c4], ctx);
    let roots = psi3.find_all_roots(ctx, rng);
    assert_eq!(roots.len(), 4, "supersingular 3-division poly must split over F_{{p^2}}");
    let mut out = Vec::with_capacity(4);
    for x0 in roots {
        let x0_2 = ctx.mul(x0, x0);
        let x0_3 = ctx.mul(x0_2, x0);
        let v = ctx.add(ctx.scale(x0_2, 6), ctx.scale(a, 2));
        let u = ctx.scale(ctx.add(ctx.add(x0_3, ctx.mul(a, x0)), b), 4);
        let w = ctx.add(u, ctx.mul(x0, v));
        let a_p = ctx.sub(a, ctx.scale(v, 5));
        let b_p = ctx.sub(b, ctx.scale(w, 7));
        out.push(ctx.j_invariant(a_p, b_p).unwrap());
    }
    out
}

pub fn compute_brandt_matrices(p: u64, rng: &mut SplitMix64) -> BrandtResult {
    let ctx = Fp2Ctx::new(p);
    let j0 = find_initial_supersingular_j(ctx, rng);
    let mut idx_map: BTreeMap<Fp2, usize> = BTreeMap::new();
    let mut j_list: Vec<Fp2> = Vec::new();
    let mut queue = VecDeque::new();
    idx_map.insert(j0, 0);
    j_list.push(j0);
    queue.push_back(j0);

    // BFS using both 2-isogenies and 3-isogenies to guarantee full supersingular component
    while let Some(j) = queue.pop_front() {
        let (a, b, _) = ctx.curve_from_j(j);
        for nb in velu_2_neighbors_fp2(a, b, ctx, rng)
            .into_iter()
            .chain(velu_3_neighbors_fp2(a, b, ctx, rng))
        {
            if let std::collections::btree_map::Entry::Vacant(e) = idx_map.entry(nb) {
                let id = j_list.len();
                e.insert(id);
                j_list.push(nb);
                queue.push_back(nb);
            }
        }
    }

    let n = j_list.len();
    let mut weights = vec![0u64; n];
    let mut b2 = vec![vec![0u64; n]; n];
    let mut b3 = vec![vec![0u64; n]; n];
    let mut mass_num_over_24 = 0u64;

    for (i, &j) in j_list.iter().enumerate() {
        let (a, b, w) = ctx.curve_from_j(j);
        weights[i] = w;
        // 1 / |Aut(E_i)| = 1 / (2 * w) = (12 / w) / 24
        mass_num_over_24 += 12 / w;
        for nb in velu_2_neighbors_fp2(a, b, ctx, rng) {
            let k = idx_map[&nb];
            b2[i][k] += 1;
        }
        for nb in velu_3_neighbors_fp2(a, b, ctx, rng) {
            let k = idx_map[&nb];
            b3[i][k] += 1;
        }
    }

    let expected_mass_num_over_24 = p - 1;
    let mass_exact = mass_num_over_24 == expected_mass_num_over_24;
    let b2_row_sums_ok = b2.iter().all(|row| row.iter().sum::<u64>() == 3);
    let b3_row_sums_ok = b3.iter().all(|row| row.iter().sum::<u64>() == 4);
    let mut mat_row_check = true;
    for i in 0..n {
        for k in 0..n {
            if weights[k] * b2[i][k] != weights[i] * b2[k][i] {
                mat_row_check = false;
            }
        }
    }
    let b2_detailed_balance_ok = mat_row_check;
    let mut mat_row_check3 = true;
    for i in 0..n {
        for k in 0..n {
            if weights[k] * b3[i][k] != weights[i] * b3[k][i] {
                mat_row_check3 = false;
            }
        }
    }
    let b3_detailed_balance_ok = mat_row_check3;

    let mat_mul = |x: &[Vec<u64>], y: &[Vec<u64>]| -> Vec<Vec<u64>> {
        let mut out = vec![vec![0u64; n]; n];
        for i in 0..n {
            for k in 0..n {
                let mut s = 0u64;
                for t in 0..n {
                    s += x[i][t] * y[t][k];
                }
                out[i][k] = s;
            }
        }
        out
    };
    let b2_b3_commute = mat_mul(&b2, &b3) == mat_mul(&b3, &b2);

    BrandtResult {
        p,
        num_ss_j: n,
        mass_num_over_24,
        expected_mass_num_over_24,
        mass_exact,
        b2_row_sums_ok,
        b3_row_sums_ok,
        b2_detailed_balance_ok,
        b3_detailed_balance_ok,
        b2_b3_commute,
        b2,
        b3,
    }
}

// ============================================================================
// 6. Polynomial Ring F_p[x], Division Polynomials psi_ell(x) & Cantor-Zassenhaus
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp {
    pub coeffs: Vec<u64>,
}

impl PolyFp {
    pub fn zero() -> Self {
        Self { coeffs: vec![] }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        let c = c % p;
        if c == 0 {
            Self::zero()
        } else {
            Self { coeffs: vec![c] }
        }
    }

    pub fn normalize(mut coeffs: Vec<u64>, p: u64) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        while coeffs.last().copied() == Some(0) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    pub fn degree(&self) -> isize {
        self.coeffs.len() as isize - 1
    }

    pub fn eval(&self, x: u64, p: u64) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = mod_add(mod_mul(acc, x, p), c, p);
        }
        acc
    }

    pub fn deriv(&self, p: u64) -> Self {
        if self.coeffs.len() <= 1 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.coeffs.len() - 1);
        for (i, &c) in self.coeffs.iter().enumerate().skip(1) {
            out.push(mod_mul(c, (i as u64) % p, p));
        }
        Self::normalize(out, p)
    }

    pub fn add(&self, other: &Self, p: u64) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, v) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *v = mod_add(a, b, p);
        }
        Self::normalize(out, p)
    }

    pub fn sub(&self, other: &Self, p: u64) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, v) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *v = mod_sub(a, b, p);
        }
        Self::normalize(out, p)
    }

    pub fn scale(&self, s: u64, p: u64) -> Self {
        let s = s % p;
        if s == 0 {
            return Self::zero();
        }
        Self::normalize(self.coeffs.iter().map(|&c| mod_mul(c, s, p)).collect(), p)
    }

    pub fn mul(&self, other: &Self, p: u64) -> Self {
        if self.coeffs.is_empty() || other.coeffs.is_empty() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                out[i + j] = mod_add(out[i + j], mod_mul(a, b, p), p);
            }
        }
        Self::normalize(out, p)
    }

    pub fn make_monic(&self, p: u64) -> Self {
        if self.coeffs.is_empty() {
            return Self::zero();
        }
        let lc_inv = mod_inv(*self.coeffs.last().unwrap(), p).unwrap();
        self.scale(lc_inv, p)
    }

    pub fn div_rem(&self, divisor: &Self, p: u64) -> (Self, Self) {
        assert!(!divisor.coeffs.is_empty());
        let mut rem = self.coeffs.clone();
        let d_deg = divisor.coeffs.len() - 1;
        let lc_inv = mod_inv(divisor.coeffs[d_deg], p).unwrap();
        if rem.len() <= d_deg {
            return (Self::zero(), Self::normalize(rem, p));
        }
        let mut q = vec![0u64; rem.len() - d_deg];
        while rem.len() > d_deg {
            let deg_diff = rem.len() - 1 - d_deg;
            let lead = *rem.last().unwrap();
            let factor = mod_mul(lead, lc_inv, p);
            q[deg_diff] = factor;
            for (i, &dc) in divisor.coeffs.iter().enumerate() {
                rem[deg_diff + i] = mod_sub(rem[deg_diff + i], mod_mul(factor, dc, p), p);
            }
            while rem.last().copied() == Some(0) {
                rem.pop();
            }
        }
        (Self::normalize(q, p), Self::normalize(rem, p))
    }

    pub fn gcd(mut a: Self, mut b: Self, p: u64) -> Self {
        while !b.coeffs.is_empty() {
            let (_, r) = a.div_rem(&b, p);
            a = b;
            b = r;
        }
        a.make_monic(p)
    }

    pub fn pow_mod(&self, mut exp: u128, modulus: &Self, p: u64) -> Self {
        let mut acc = Self::constant(1, p);
        let mut base = self.div_rem(modulus, p).1;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc.mul(&base, p).div_rem(modulus, p).1;
            }
            base = base.mul(&base, p).div_rem(modulus, p).1;
            exp >>= 1;
        }
        acc
    }

    /// Return all monic irreducible factors of exact degree `target_deg` dividing a squarefree polynomial `self`.
    pub fn irreducible_factors_of_degree(
        &self,
        target_deg: usize,
        p: u64,
        rng: &mut SplitMix64,
    ) -> Vec<Self> {
        let mut f = self.make_monic(p);
        if f.degree() < target_deg as isize {
            return vec![];
        }
        // Make squarefree via gcd(f, f')
        let df = f.deriv(p);
        if !df.coeffs.is_empty() {
            let g = Self::gcd(f.clone(), df, p);
            if g.degree() > 0 {
                f = f.div_rem(&g, p).0.make_monic(p);
            }
        }
        let x = Self::normalize(vec![0, 1], p);
        let mut xp = x.clone();
        // Distinct-degree factorization up to target_deg
        let mut exact_deg_prod = Self::constant(1, p);
        for d in 1..=target_deg {
            if f.degree() < d as isize {
                break;
            }
            xp = xp.pow_mod(u128::from(p), &f, p);
            let diff = xp.sub(&x, p);
            let gd = Self::gcd(f.clone(), diff, p);
            if gd.degree() > 0 {
                if d == target_deg {
                    exact_deg_prod = gd.clone();
                }
                f = f.div_rem(&gd, p).0.make_monic(p);
                if !f.coeffs.is_empty() {
                    xp = xp.div_rem(&f, p).1;
                }
            }
        }
        if exact_deg_prod.degree() < target_deg as isize {
            return vec![];
        }
        // Equal-degree Cantor-Zassenhaus factorization for degree target_deg
        let mut out = Vec::new();
        let mut stack = vec![exact_deg_prod];
        // Compute (p^target_deg - 1) / 2 in u128 (target_deg <= 5, p <= 2^19 => p^5 < 2^95 < 2^128)
        let mut p_pow: u128 = 1;
        for _ in 0..target_deg {
            p_pow *= u128::from(p);
        }
        let exp = (p_pow - 1) / 2;
        while let Some(cur) = stack.pop() {
            let deg = cur.degree() as usize;
            if deg == target_deg {
                out.push(cur.make_monic(p));
                continue;
            }
            loop {
                let mut r_coeffs = Vec::with_capacity(deg);
                for _ in 0..deg {
                    r_coeffs.push(rng.gen_range(p));
                }
                let r = Self::normalize(r_coeffs, p);
                if r.degree() <= 0 {
                    continue;
                }
                let g0 = Self::gcd(r.clone(), cur.clone(), p);
                if g0.degree() > 0 && (g0.degree() as usize) < deg {
                    let q = cur.div_rem(&g0, p).0.make_monic(p);
                    stack.push(g0);
                    stack.push(q);
                    break;
                }
                let rp = r.pow_mod(exp, &cur, p).sub(&Self::constant(1, p), p);
                let g1 = Self::gcd(rp, cur.clone(), p);
                if g1.degree() > 0 && (g1.degree() as usize) < deg {
                    let q = cur.div_rem(&g1, p).0.make_monic(p);
                    stack.push(g1);
                    stack.push(q);
                    break;
                }
            }
        }
        out
    }
}

/// Reduced n-th division polynomial g_n(x) over F_p for E: y^2 = x^3 + a x + b
/// (equals psi_n(x) for odd n, and psi_n(x)/(2y) for even n).
pub fn division_poly_odd(a: u64, b: u64, p: u64, n: usize) -> PolyFp {
    assert!(n % 2 == 1 && n >= 3);
    let f4 = PolyFp::normalize(
        vec![
            mod_mul(4, b, p),
            mod_mul(4, a, p),
            0,
            4 % p,
        ],
        p,
    );
    let f4_sq = f4.mul(&f4, p);
    let a2 = mod_mul(a, a, p);
    let a3 = mod_mul(a2, a, p);
    let b2 = mod_mul(b, b, p);

    let mut g: Vec<PolyFp> = Vec::with_capacity(n + 1);
    g.push(PolyFp::zero()); // g_0
    g.push(PolyFp::constant(1, p)); // g_1
    g.push(PolyFp::constant(1, p)); // g_2
    // g_3 = 3 x^4 + 6 a x^2 + 12 b x - a^2
    g.push(PolyFp::normalize(
        vec![
            mod_neg(a2, p),
            mod_mul(12, b, p),
            mod_mul(6, a, p),
            0,
            3 % p,
        ],
        p,
    ));
    // g_4 = 2 x^6 + 10 a x^4 + 40 b x^3 - 10 a^2 x^2 - 8 a b x - 2 a^3 - 16 b^2
    g.push(PolyFp::normalize(
        vec![
            mod_neg(mod_add(mod_mul(2, a3, p), mod_mul(16, b2, p), p), p),
            mod_neg(mod_mul(8, mod_mul(a, b, p), p), p),
            mod_neg(mod_mul(10, a2, p), p),
            mod_mul(40, b, p),
            mod_mul(10, a, p),
            0,
            2 % p,
        ],
        p,
    ));
    for k in 5..=n {
        if k % 2 == 1 {
            let m = (k - 1) / 2;
            let gm2 = g[m].mul(&g[m], p);
            let gm3 = gm2.mul(&g[m], p);
            let gm1_2 = g[m + 1].mul(&g[m + 1], p);
            let gm1_3 = gm1_2.mul(&g[m + 1], p);
            let t1 = g[m + 2].mul(&gm3, p);
            let t2 = g[m - 1].mul(&gm1_3, p);
            let gk = if m % 2 == 0 {
                f4_sq.mul(&t1, p).sub(&t2, p)
            } else {
                t1.sub(&f4_sq.mul(&t2, p), p)
            };
            g.push(gk);
        } else {
            let m = k / 2;
            let gm_m1_sq = g[m - 1].mul(&g[m - 1], p);
            let gm_p1_sq = g[m + 1].mul(&g[m + 1], p);
            let diff = g[m + 2].mul(&gm_m1_sq, p).sub(&g[m - 2].mul(&gm_p1_sq, p), p);
            g.push(g[m].mul(&diff, p));
        }
    }
    g[n].clone()
}

// ============================================================================
// 7. Short Weierstrass Elliptic Curve E(F_p) & Fast Point Counting
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Point {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl Point {
    pub const INF: Point = Point { x: 0, y: 0, inf: true };
    pub fn new(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl CurveFp {
    pub fn new(p: u64, a: u64, b: u64) -> Option<Self> {
        let a = a % p;
        let b = b % p;
        let d = mod_add(
            mod_mul(4, mod_mul(a, mod_mul(a, a, p), p), p),
            mod_mul(27, mod_mul(b, b, p), p),
            p,
        );
        if d == 0 {
            return None;
        }
        Some(Self { p, a, b })
    }

    pub fn j_invariant(&self) -> u64 {
        let a3 = mod_mul(self.a, mod_mul(self.a, self.a, self.p), self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let num = mod_mul(4, a3, self.p);
        let den = mod_add(num, mod_mul(27, b2, self.p), self.p);
        mod_mul(1728 % self.p, mod_mul(num, mod_inv(den, self.p).unwrap(), self.p), self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = mod_mul(pt.y, pt.y, self.p);
        let rhs = mod_add(
            mod_add(
                mod_mul(pt.x, mod_mul(pt.x, pt.x, self.p), self.p),
                mod_mul(self.a, pt.x, self.p),
                self.p,
            ),
            self.b,
            self.p,
        );
        lhs == rhs
    }

    pub fn neg(&self, pt: Point) -> Point {
        if pt.inf {
            Point::INF
        } else {
            Point::new(pt.x, mod_neg(pt.y, self.p))
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if mod_add(p1.y, p2.y, self.p) == 0 {
                return Point::INF;
            }
            let num = mod_add(mod_mul(3, mod_mul(p1.x, p1.x, self.p), self.p), self.a, self.p);
            let den = mod_add(p1.y, p1.y, self.p);
            let lam = mod_mul(num, mod_inv(den, self.p).unwrap(), self.p);
            let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(p1.x, p1.x, self.p), self.p);
            let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, self.p), self.p), p1.y, self.p);
            return Point::new(x3, y3);
        }
        let num = mod_sub(p2.y, p1.y, self.p);
        let den = mod_sub(p2.x, p1.x, self.p);
        let lam = mod_mul(num, mod_inv(den, self.p).unwrap(), self.p);
        let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), p1.x, self.p), p2.x, self.p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, self.p), self.p), p1.y, self.p);
        Point::new(x3, y3)
    }

    pub fn add_counted(&self, p1: Point, p2: Point, ops: &mut OpCounter) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if mod_add(p1.y, p2.y, self.p) == 0 {
                return Point::INF;
            }
            ops.fmul += 4;
            ops.finv += 1;
            let num = mod_add(mod_mul(3, mod_mul(p1.x, p1.x, self.p), self.p), self.a, self.p);
            let den = mod_add(p1.y, p1.y, self.p);
            let lam = mod_mul(num, mod_inv(den, self.p).unwrap(), self.p);
            let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(p1.x, p1.x, self.p), self.p);
            let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, self.p), self.p), p1.y, self.p);
            return Point::new(x3, y3);
        }
        ops.fmul += 3;
        ops.finv += 1;
        let num = mod_sub(p2.y, p1.y, self.p);
        let den = mod_sub(p2.x, p1.x, self.p);
        let lam = mod_mul(num, mod_inv(den, self.p).unwrap(), self.p);
        let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), p1.x, self.p), p2.x, self.p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, self.p), self.p), p1.y, self.p);
        Point::new(x3, y3)
    }

    pub fn mul(&self, mut pt: Point, mut k: u64) -> Point {
        let mut acc = Point::INF;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let rhs = mod_add(
                mod_add(
                    mod_mul(x, mod_mul(x, x, self.p), self.p),
                    mod_mul(self.a, x, self.p),
                    self.p,
                ),
                self.b,
                self.p,
            );
            if let Some(y) = mod_sqrt(rhs, self.p) {
                let y = if rng.next_u64() & 1 == 0 { y } else { mod_neg(y, self.p) };
                return Point::new(x, y);
            }
        }
    }

    pub fn quadratic_twist(&self) -> (Self, u64) {
        let d = smallest_non_residue(self.p);
        let d2 = mod_mul(d, d, self.p);
        let d3 = mod_mul(d2, d, self.p);
        let twist = Self::new(self.p, mod_mul(self.a, d2, self.p), mod_mul(self.b, d3, self.p))
            .expect("valid twist");
        (twist, d)
    }

    /// Exact #E(F_p) via Shanks-Mestre BSGS (fast for p up to ~2^32).
    pub fn count_points(&self) -> u64 {
        if self.p <= 2000 {
            let mut cnt = 1u64;
            for x in 0..self.p {
                let rhs = mod_add(
                    mod_add(
                        mod_mul(x, mod_mul(x, x, self.p), self.p),
                        mod_mul(self.a, x, self.p),
                        self.p,
                    ),
                    self.b,
                    self.p,
                );
                if rhs == 0 {
                    cnt += 1;
                } else if legendre_symbol(rhs, self.p) == 1 {
                    cnt += 2;
                }
            }
            return cnt;
        }
        let mut rng = SplitMix64::new(self.p ^ (self.a << 17) ^ (self.b << 33) ^ 0x517c_c1b7);
        let bound = (2.0 * (self.p as f64).sqrt()).floor() as u64;
        let lo = self.p + 1 - bound;
        let hi = self.p + 1 + bound;
        let m = ((2 * bound + 1) as f64).sqrt().ceil() as u64 + 1;
        let mut candidates: Vec<u64> = Vec::new();
        let (twist, _) = self.quadratic_twist();

        for attempt in 0..64u32 {
            let use_twist = attempt & 1 == 1;
            let cur = if use_twist { twist } else { *self };
            let pt = cur.random_point(&mut rng);
            let mut baby: HashMap<u64, Vec<(u64, u64)>> = HashMap::with_capacity(m as usize + 2);
            let mut acc = Point::INF;
            for j in 0..=m {
                if !acc.inf {
                    baby.entry(acc.x).or_default().push((acc.y, j));
                } else {
                    baby.entry(u64::MAX).or_default().push((0, j));
                }
                acc = cur.add(acc, pt);
            }
            let step = cur.mul(pt, m);
            let mut cur_giant = cur.mul(pt, lo);
            let mut hits = Vec::new();
            let max_i = (hi - lo) / m + 2;
            for i in 0..=max_i {
                let base_n = lo + i * m;
                if cur_giant.inf {
                    if let Some(v) = baby.get(&u64::MAX) {
                        for &(_, j) in v {
                            if base_n >= j {
                                let n_cand = base_n - j;
                                if n_cand >= lo && n_cand <= hi {
                                    hits.push(n_cand);
                                }
                            }
                            let n_cand2 = base_n + j;
                            if n_cand2 >= lo && n_cand2 <= hi {
                                hits.push(n_cand2);
                            }
                        }
                    }
                } else if let Some(v) = baby.get(&cur_giant.x) {
                    for &(by, j) in v {
                        if by == cur_giant.y && base_n >= j {
                            let n_cand = base_n - j;
                            if n_cand >= lo && n_cand <= hi {
                                hits.push(n_cand);
                            }
                        }
                        if mod_add(by, cur_giant.y, self.p) == 0 {
                            let n_cand = base_n + j;
                            if n_cand >= lo && n_cand <= hi {
                                hits.push(n_cand);
                            }
                        }
                    }
                }
                cur_giant = cur.add(cur_giant, step);
            }
            // Convert twist order back to original curve order: N + N_twist = 2p + 2
            let mut mapped: Vec<u64> = hits
                .into_iter()
                .map(|n_cand| if use_twist { 2 * self.p + 2 - n_cand } else { n_cand })
                .filter(|&n_cand| n_cand >= lo && n_cand <= hi)
                .collect();
            mapped.sort_unstable();
            mapped.dedup();
            if candidates.is_empty() {
                candidates = mapped;
            } else {
                candidates.retain(|c| mapped.binary_search(c).is_ok());
            }
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        // Fallback direct Legendre sum if ever ambiguous
        let mut cnt = 1u64;
        for x in 0..self.p {
            let rhs = mod_add(
                mod_add(
                    mod_mul(x, mod_mul(x, x, self.p), self.p),
                    mod_mul(self.a, x, self.p),
                    self.p,
                ),
                self.b,
                self.p,
            );
            if rhs == 0 {
                cnt += 1;
            } else if legendre_symbol(rhs, self.p) == 1 {
                cnt += 2;
            }
        }
        cnt
    }
}

// ============================================================================
// 8. Exact Kohel-Velu Rational ell-Isogenies & Exact Duals hat(phi) over F_p
// ============================================================================

#[derive(Clone, Debug)]
pub struct VeluIsogeny {
    pub domain: CurveFp,
    pub codomain: CurveFp,
    pub degree: u64,
    pub h: PolyFp,
    pub h1: PolyFp,
    pub h2: PolyFp,
    pub h3: PolyFp,
    pub p1: u64,
}

impl VeluIsogeny {
    /// Construct a 2-isogeny from a rational 2-torsion point (x0, 0).
    pub fn from_2_torsion(domain: CurveFp, x0: u64) -> Option<Self> {
        let p = domain.p;
        let x0 = x0 % p;
        let t = mod_add(mod_mul(3, mod_mul(x0, x0, p), p), domain.a, p);
        let w = mod_mul(x0, t, p);
        let a_p = mod_sub(domain.a, mod_mul(5, t, p), p);
        let b_p = mod_sub(domain.b, mod_mul(7, w, p), p);
        let codomain = CurveFp::new(p, a_p, b_p)?;
        let h = PolyFp::normalize(vec![mod_neg(x0, p), 1], p);
        let h1 = h.deriv(p);
        let h2 = h1.deriv(p);
        let h3 = h2.deriv(p);
        Some(Self {
            domain,
            codomain,
            degree: 2,
            h,
            h1,
            h2,
            h3,
            p1: x0,
        })
    }

    /// Construct an odd-degree ell = 2d+1 Kohel-Velu isogeny from a monic squarefree
    /// kernel polynomial h(x) in F_p[x] of degree d = (ell-1)/2.
    pub fn from_odd_kernel_poly(domain: CurveFp, degree: u64, h_in: PolyFp) -> Option<Self> {
        assert!(degree % 2 == 1 && degree >= 3);
        let p = domain.p;
        let h = h_in.make_monic(p);
        let d = ((degree - 1) / 2) as usize;
        if h.degree() != d as isize {
            return None;
        }
        // Elementary symmetric sums sigma_1, sigma_2, sigma_3 from monic h(x) = x^d - s1 x^{d-1} + s2 x^{d-2} - s3 x^{d-3} + ...
        let s1 = mod_neg(h.coeffs[d - 1], p);
        let s2 = if d >= 2 { h.coeffs[d - 2] } else { 0 };
        let s3 = if d >= 3 { mod_neg(h.coeffs[d - 3], p) } else { 0 };
        // Power sums p1, p2, p3 via Newton's identities
        let p1 = s1;
        let p2 = mod_sub(mod_mul(s1, s1, p), mod_mul(2, s2, p), p);
        let p3 = mod_add(
            mod_sub(
                mod_mul(s1, mod_mul(s1, s1, p), p),
                mod_mul(3, mod_mul(s1, s2, p), p),
                p,
            ),
            mod_mul(3, s3, p),
            p,
        );
        // v = 6 p2 + 2 a d, w = 10 p3 + 6 a p1 + 4 b d
        let d_u = (d as u64) % p;
        let v = mod_add(mod_mul(6, p2, p), mod_mul(2, mod_mul(domain.a, d_u, p), p), p);
        let w = mod_add(
            mod_add(
                mod_mul(10, p3, p),
                mod_mul(6, mod_mul(domain.a, p1, p), p),
                p,
            ),
            mod_mul(4, mod_mul(domain.b, d_u, p), p),
            p,
        );
        let a_p = mod_sub(domain.a, mod_mul(5, v, p), p);
        let b_p = mod_sub(domain.b, mod_mul(7, w, p), p);
        let codomain = CurveFp::new(p, a_p, b_p)?;
        let h1 = h.deriv(p);
        let h2 = h1.deriv(p);
        let h3 = h2.deriv(p);
        Some(Self {
            domain,
            codomain,
            degree,
            h,
            h1,
            h2,
            h3,
            p1,
        })
    }

    /// Evaluate phi(P) on domain E(F_p) -> codomain E'(F_p).
    pub fn eval(&self, pt: Point) -> Point {
        if pt.inf {
            return Point::INF;
        }
        let p = self.domain.p;
        if self.degree == 2 {
            let x0 = self.p1;
            if pt.x == x0 {
                return Point::INF;
            }
            let t = mod_add(mod_mul(3, mod_mul(x0, x0, p), p), self.domain.a, p);
            let dx = mod_sub(pt.x, x0, p);
            let inv_dx = mod_inv(dx, p).unwrap();
            let inv_dx2 = mod_mul(inv_dx, inv_dx, p);
            let nx = mod_add(pt.x, mod_mul(t, inv_dx, p), p);
            let ny = mod_mul(pt.y, mod_sub(1, mod_mul(t, inv_dx2, p), p), p);
            return Point::new(nx, ny);
        }
        let hv = self.h.eval(pt.x, p);
        if hv == 0 {
            return Point::INF;
        }
        let inv_h = mod_inv(hv, p).unwrap();
        let inv_h2 = mod_mul(inv_h, inv_h, p);
        let inv_h3 = mod_mul(inv_h2, inv_h, p);
        let h1v = self.h1.eval(pt.x, p);
        let h2v = self.h2.eval(pt.x, p);
        let h3v = self.h3.eval(pt.x, p);

        // S1 = h'/h, S2 = ((h')^2 - h h'')/h^2, S3 = (2 (h')^3 - 3 h h' h'' + h^2 h''')/(2 h^3)
        let s1 = mod_mul(h1v, inv_h, p);
        let h1_sq = mod_mul(h1v, h1v, p);
        let hh2 = mod_mul(hv, h2v, p);
        let s2 = mod_mul(mod_sub(h1_sq, hh2, p), inv_h2, p);
        let inv2 = mod_inv(2, p).unwrap();
        let t_a = mod_mul(2, mod_mul(h1_sq, h1v, p), p);
        let t_b = mod_mul(3, mod_mul(hh2, h1v, p), p);
        let t_c = mod_mul(mod_mul(hv, hv, p), h3v, p);
        let s3 = mod_mul(mod_add(mod_sub(t_a, t_b, p), t_c, p), mod_mul(inv2, inv_h3, p), p);

        let x2 = mod_mul(pt.x, pt.x, p);
        let fx = mod_add(
            mod_add(mod_mul(x2, pt.x, p), mod_mul(self.domain.a, pt.x, p), p),
            self.domain.b,
            p,
        );
        let dfx = mod_add(mod_mul(3, x2, p), self.domain.a, p);
        let deg_mod = self.degree % p;

        // X = ell * x - 2 p1 + 4 f(x) S2 - 2 f'(x) S1
        let nx = mod_sub(
            mod_add(
                mod_sub(mod_mul(deg_mod, pt.x, p), mod_mul(2, self.p1, p), p),
                mod_mul(4, mod_mul(fx, s2, p), p),
                p,
            ),
            mod_mul(2, mod_mul(dfx, s1, p), p),
            p,
        );
        // X' = ell - 8 f(x) S3 + 6 f'(x) S2 - 12 x S1
        let dx_prime = mod_sub(
            mod_add(
                mod_sub(deg_mod, mod_mul(8, mod_mul(fx, s3, p), p), p),
                mod_mul(6, mod_mul(dfx, s2, p), p),
                p,
            ),
            mod_mul(12, mod_mul(pt.x, s1, p), p),
            p,
        );
        let ny = mod_mul(pt.y, dx_prime, p);
        Point::new(nx, ny)
    }

    /// Verify candidate isogeny is an exact homomorphism on 6 random points.
    pub fn self_verify(&self, rng: &mut SplitMix64) -> bool {
        for _ in 0..6 {
            let p1 = self.domain.random_point(rng);
            let p2 = self.domain.random_point(rng);
            let q1 = self.eval(p1);
            let q2 = self.eval(p2);
            let q12 = self.eval(self.domain.add(p1, p2));
            if !self.codomain.is_on_curve(q1)
                || !self.codomain.is_on_curve(q2)
                || !self.codomain.is_on_curve(q12)
            {
                return false;
            }
            if self.codomain.add(q1, q2) != q12 {
                return false;
            }
        }
        true
    }
}

/// Exact dual isogeny hat(phi): E' -> E represented as Velu isogeny E' -> E'' followed by
/// canonical rescaling isomorphism (x, y) -> (ell^{-2} x, ell^{-3} y) onto E.
#[derive(Clone, Debug)]
pub struct DualVeluIsogeny {
    pub velu: VeluIsogeny,
    pub scale_x: u64,
    pub scale_y: u64,
    pub target: CurveFp,
}

impl DualVeluIsogeny {
    pub fn eval(&self, pt: Point) -> Point {
        let q = self.velu.eval(pt);
        if q.inf {
            return Point::INF;
        }
        Point::new(
            mod_mul(q.x, self.scale_x, self.target.p),
            mod_mul(q.y, self.scale_y, self.target.p),
        )
    }
}

/// Build monic kernel polynomial from an order-ell point T on curve or its quadratic twist.
pub fn kernel_poly_from_point(curve: CurveFp, t_pt: Point, ell: u64, x_scale: u64) -> PolyFp {
    let p = curve.p;
    let d = ((ell - 1) / 2) as usize;
    let mut poly = PolyFp::constant(1, p);
    let mut cur = t_pt;
    for _ in 0..d {
        let xi = mod_mul(cur.x, x_scale, p);
        let lin = PolyFp::normalize(vec![mod_neg(xi, p), 1], p);
        poly = poly.mul(&lin, p);
        cur = curve.add(cur, t_pt);
    }
    poly.make_monic(p)
}

/// Find an order-ell point on curve E (of known order n_order) when ell | n_order.
pub fn find_order_ell_point(curve: CurveFp, n_order: u64, ell: u64, rng: &mut SplitMix64) -> Option<Point> {
    if !n_order.is_multiple_of(ell) {
        return None;
    }
    let cof = n_order / ell;
    for _ in 0..64 {
        let pt = curve.random_point(rng);
        let t = curve.mul(pt, cof);
        if !t.inf && curve.mul(t, ell).inf {
            return Some(t);
        }
    }
    None
}

/// Enumerate all distinct F_p-rational ell-isogenies from E for ell in {2, 3, 5, 7, 11}.
pub fn find_rational_isogenies(
    curve: CurveFp,
    n_order: u64,
    ell: u64,
    rng: &mut SplitMix64,
) -> Vec<VeluIsogeny> {
    let p = curve.p;
    let mut out: Vec<VeluIsogeny> = Vec::new();
    let mut seen_h: Vec<Vec<u64>> = Vec::new();

    if ell == 2 {
        let f = PolyFp::normalize(vec![curve.b, curve.a, 0, 1], p);
        for lin in f.irreducible_factors_of_degree(1, p, rng) {
            let x0 = mod_neg(lin.coeffs[0], p);
            if let Some(iso) = VeluIsogeny::from_2_torsion(curve, x0) {
                if iso.self_verify(rng) && !seen_h.contains(&iso.h.coeffs) {
                    seen_h.push(iso.h.coeffs.clone());
                    out.push(iso);
                }
            }
        }
        return out;
    }

    let d = ((ell - 1) / 2) as usize;
    let psi = division_poly_odd(curve.a, curve.b, p, ell as usize);

    // Case 1: Irreducible factor of degree d of psi_ell(x) (covers ell=3 linear too!)
    for fac in psi.irreducible_factors_of_degree(d, p, rng) {
        if let Some(iso) = VeluIsogeny::from_odd_kernel_poly(curve, ell, fac) {
            if iso.self_verify(rng) && !seen_h.contains(&iso.h.coeffs) {
                seen_h.push(iso.h.coeffs.clone());
                out.push(iso);
            }
        }
    }

    // Case 2 (d >= 2): Split kernel from E(F_p)[ell] (eigenvalue +1)
    if d >= 2 && n_order.is_multiple_of(ell) {
        for _ in 0..8 {
            if let Some(t) = find_order_ell_point(curve, n_order, ell, rng) {
                let h = kernel_poly_from_point(curve, t, ell, 1);
                if !seen_h.contains(&h.coeffs) {
                    if let Some(iso) = VeluIsogeny::from_odd_kernel_poly(curve, ell, h) {
                        if iso.self_verify(rng) {
                            seen_h.push(iso.h.coeffs.clone());
                            out.push(iso);
                        }
                    }
                }
            }
        }
    }

    // Case 3 (d >= 2): Split kernel from quadratic twist E^d(F_p)[ell] (eigenvalue -1)
    let n_twist = 2 * p + 2 - n_order;
    if d >= 2 && n_twist.is_multiple_of(ell) {
        let (twist, d_nr) = curve.quadratic_twist();
        let inv_d = mod_inv(d_nr, p).unwrap();
        for _ in 0..8 {
            if let Some(t) = find_order_ell_point(twist, n_twist, ell, rng) {
                let h = kernel_poly_from_point(twist, t, ell, inv_d);
                if !seen_h.contains(&h.coeffs) {
                    if let Some(iso) = VeluIsogeny::from_odd_kernel_poly(curve, ell, h) {
                        if iso.self_verify(rng) {
                            seen_h.push(iso.h.coeffs.clone());
                            out.push(iso);
                        }
                    }
                }
            }
        }
    }

    out
}

/// Find the exact dual isogeny hat(phi): E' -> E satisfying hat(phi)(phi(P)) = [ell]P.
pub fn find_dual_isogeny(
    phi: &VeluIsogeny,
    n_order: u64,
    rng: &mut SplitMix64,
) -> Option<DualVeluIsogeny> {
    let p = phi.domain.p;
    let ell = phi.degree;
    let ell2 = mod_mul(ell % p, ell % p, p);
    let ell3 = mod_mul(ell2, ell % p, p);
    let ell4 = mod_mul(ell2, ell2, p);
    let ell6 = mod_mul(ell3, ell3, p);
    let target_a = mod_mul(ell4, phi.domain.a, p);
    let target_b = mod_mul(ell6, phi.domain.b, p);
    let scale_x = mod_inv(ell2, p)?;
    let scale_y = mod_inv(ell3, p)?;

    let test_pts: Vec<Point> = (0..6).map(|_| phi.domain.random_point(rng)).collect();
    let candidates = find_rational_isogenies(phi.codomain, n_order, ell, rng);
    for cand in candidates {
        if cand.codomain.a != target_a || cand.codomain.b != target_b {
            continue;
        }
        // Check both +scale_y and -scale_y in case of sign choice
        for &sy in &[scale_y, mod_neg(scale_y, p)] {
            let dual = DualVeluIsogeny {
                velu: cand.clone(),
                scale_x,
                scale_y: sy,
                target: phi.domain,
            };
            if test_pts
                .iter()
                .all(|&pt| dual.eval(phi.eval(pt)) == phi.domain.mul(pt, ell))
            {
                return Some(dual);
            }
        }
    }
    None
}

// ============================================================================
// 9. Pollard Rho Solvers (Raw, Negation-Only, CM 6-Orbit, W=16 Negation)
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub enum RhoEquivMode {
    Raw,
    Negation,
    CmSixOrbit { omega: u64, omega2: u64, lambda: u64, lambda2: u64 },
}

#[derive(Clone, Copy, Debug)]
struct RhoWalkState {
    pt: Point,
    a: u64,
    b: u64,
}

#[derive(Clone, Copy, Debug)]
struct RhoBranch {
    pt: Point,
    da: u64,
    db: u64,
}

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u64,
    pub ops: OpCounter,
    pub working_bytes: usize,
}

#[inline]
fn canonicalize_state(
    curve: CurveFp,
    n: u64,
    st: RhoWalkState,
    mode: RhoEquivMode,
) -> (RhoWalkState, bool) {
    if st.pt.inf {
        return (st, false);
    }
    let p = curve.p;
    match mode {
        RhoEquivMode::Raw => (st, false),
        RhoEquivMode::Negation => {
            let ny = mod_neg(st.pt.y, p);
            if ny < st.pt.y {
                (
                    RhoWalkState {
                        pt: Point::new(st.pt.x, ny),
                        a: mod_neg(st.a, n),
                        b: mod_neg(st.b, n),
                    },
                    true,
                )
            } else {
                (st, false)
            }
        }
        RhoEquivMode::CmSixOrbit {
            omega,
            omega2,
            lambda,
            lambda2,
        } => {
            let x0 = st.pt.x;
            let x1 = mod_mul(x0, omega, p);
            let x2 = mod_mul(x0, omega2, p);
            let (cx, mult) = if x0 <= x1 && x0 <= x2 {
                (x0, 1u64)
            } else if x1 <= x0 && x1 <= x2 {
                (x1, lambda)
            } else {
                (x2, lambda2)
            };
            let mut a = mod_mul(st.a, mult, n);
            let mut b = mod_mul(st.b, mult, n);
            let mut cy = st.pt.y;
            let ny = mod_neg(cy, p);
            let mut transformed = mult != 1;
            if ny < cy {
                cy = ny;
                a = mod_neg(a, n);
                b = mod_neg(b, n);
                transformed = true;
            }
            (
                RhoWalkState {
                    pt: Point::new(cx, cy),
                    a,
                    b,
                },
                transformed,
            )
        }
    }
}

/// W=16 branch Pollard rho (Brent cycle detection with deterministic sterile-cycle avoidance
/// and honest restart accounting). Working state size is strictly O(1) (< 1 KiB).
pub fn pollard_rho_w16(
    curve: CurveFp,
    n: u64,
    g: Point,
    q: Point,
    mode: RhoEquivMode,
    seed: u64,
) -> RhoSolveResult {
    const W: usize = 16;
    let working_bytes = W * std::mem::size_of::<RhoBranch>()
        + 4 * std::mem::size_of::<RhoWalkState>();
    let mut rng = SplitMix64::new(seed);
    let mut total_steps = 0u64;
    let mut restarts = 0u64;
    let mut ops = OpCounter::default();

    let hash_idx = |pt: Point| -> usize {
        if pt.inf {
            0
        } else {
            let h = pt.x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ (pt.x >> 11);
            ((h ^ (h >> 23)) as usize) & (W - 1)
        }
    };

    for attempt in 0..64u64 {
        if attempt > 0 {
            restarts += 1;
        }
        let mut branches = [RhoBranch {
            pt: Point::INF,
            da: 0,
            db: 0,
        }; W];
        for br in &mut branches {
            let da = 1 + rng.gen_range(n - 1);
            let db = 1 + rng.gen_range(n - 1);
            let pt = curve.add(curve.mul(g, da), curve.mul(q, db));
            *br = RhoBranch { pt, da, db };
        }

        let step_fn = |st: RhoWalkState, ops: &mut OpCounter| -> RhoWalkState {
            let idx0 = hash_idx(st.pt);
            for off in 0..4usize {
                let idx = (idx0 + off) & (W - 1);
                let br = branches[idx];
                let raw_next = RhoWalkState {
                    pt: curve.add_counted(st.pt, br.pt, ops),
                    a: mod_add(st.a, br.da, n),
                    b: mod_add(st.b, br.db, n),
                };
                let (canon, transformed) = canonicalize_state(curve, n, raw_next, mode);
                // Deterministic sterile 2-cycle / 3-cycle avoidance: pure function of st.pt
                if transformed && (canon.pt == st.pt || hash_idx(canon.pt) == idx) && off < 3 {
                    continue;
                }
                return canon;
            }
            unreachable!()
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let init_pt = curve.add(curve.mul(g, a0), curve.mul(q, b0));
        let (start, _) = canonicalize_state(
            curve,
            n,
            RhoWalkState {
                pt: init_pt,
                a: a0,
                b: b0,
            },
            mode,
        );

        // Brent's cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tortoise = start;
        let mut hare = step_fn(start, &mut ops);
        total_steps += 1;

        let step_cap = 16 * ((n as f64).sqrt().ceil() as u64).max(64);
        let mut local_steps = 1u64;
        while tortoise.pt != hare.pt && local_steps < step_cap {
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare, &mut ops);
            lam += 1;
            local_steps += 1;
            total_steps += 1;
        }

        if tortoise.pt == hare.pt {
            // Check if nontrivial relation (da, db) mod N solves Q = [k]G
            let db = mod_sub(tortoise.b, hare.b, n);
            let da = mod_sub(hare.a, tortoise.a, n);
            if db != 0 {
                if let Some(inv_db) = mod_inv(db, n) {
                    let k = mod_mul(da, inv_db, n);
                    if curve.mul(g, k) == q {
                        return RhoSolveResult {
                            recovered_k: k,
                            verified: true,
                            steps: total_steps,
                            restarts,
                            ops,
                            working_bytes,
                        };
                    }
                }
            }
            // Fruitless cycle (e.g., 2-cycle or 3-cycle in equivalence class): restart with fresh branches
        }
    }

    RhoSolveResult {
        recovered_k: 0,
        verified: false,
        steps: total_steps,
        restarts,
        ops,
        working_bytes,
    }
}

// ============================================================================
// 10. Curve Corpus Generators
// ============================================================================

pub fn generate_prime_in_bits(bits: u32, mod_m: u64, mod_r: u64, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let mut cand = lo + rng.gen_range(hi - lo + 1);
        cand |= 1;
        if mod_m > 1 && cand % mod_m != mod_r {
            continue;
        }
        if cand > 13 && is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Find a generator of prime-order curve E(F_p) of order n.
pub fn find_generator_prime_order(curve: CurveFp, n: u64, rng: &mut SplitMix64) -> Point {
    loop {
        let pt = curve.random_point(rng);
        if !pt.inf && curve.mul(pt, n).inf {
            return pt;
        }
    }
}

/// Generate an ordinary curve of exact bitwidth `bits` with rational ell-torsion (ell in {2, 3, 5}).
pub fn generate_ordinary_curve_with_ell_torsion(
    bits: u32,
    ell: u64,
    rng: &mut SplitMix64,
) -> (CurveFp, u64, VeluIsogeny, DualVeluIsogeny) {
    loop {
        let p = generate_prime_in_bits(bits, 1, 0, rng);
        for _ in 0..80 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let Some(curve) = CurveFp::new(p, a, b) else {
                continue;
            };
            let j = curve.j_invariant();
            if j == 0 || j == (1728 % p) {
                continue;
            }
            let n = curve.count_points();
            if n == p || !n.is_multiple_of(ell) {
                continue;
            }
            // Ensure ordinary (trace t != 0 mod p, automatic for n != p+1)
            if n == p + 1 {
                continue;
            }
            // Ensure rational ell-torsion point exists in E(F_p)
            let Some(t_pt) = find_order_ell_point(curve, n, ell, rng) else {
                continue;
            };
            let phi_opt = if ell == 2 {
                VeluIsogeny::from_2_torsion(curve, t_pt.x)
            } else {
                let h = kernel_poly_from_point(curve, t_pt, ell, 1);
                VeluIsogeny::from_odd_kernel_poly(curve, ell, h)
            };
            let Some(phi) = phi_opt else {
                continue;
            };
            if !phi.self_verify(rng) {
                continue;
            }
            if let Some(dual) = find_dual_isogeny(&phi, n, rng) {
                return (curve, n, phi, dual);
            }
        }
    }
}

/// Generate a prime-order j=0 curve y^2 = x^3 + b with p == 1 (mod 3), plus exact (omega, lambda).
pub fn generate_cm_j0_prime_order_curve(
    bits: u32,
    rng: &mut SplitMix64,
) -> (CurveFp, u64, Point, u64, u64) {
    loop {
        let p = generate_prime_in_bits(bits, 3, 1, rng);
        // Find primitive cube root of unity omega in F_p^*
        let mut omega = 0u64;
        for g_cand in 2..p {
            let w = mod_pow(g_cand, (p - 1) / 3, p);
            if w != 1 {
                omega = w;
                break;
            }
        }
        if omega == 0 {
            continue;
        }
        for _ in 0..40 {
            let b = 1 + rng.gen_range(p - 1);
            let Some(curve) = CurveFp::new(p, 0, b) else {
                continue;
            };
            let n = curve.count_points();
            if n == p || !is_prime_u64(n) || n % 3 != 1 {
                continue;
            }
            let gen = find_generator_prime_order(curve, n, rng);
            // Find eigenvalue lambda of psi(x, y) = (omega*x, y) on <G>
            let psi_g = Point::new(mod_mul(gen.x, omega, p), gen.y);
            let mut lam = 0u64;
            for c in 2..n {
                let w = mod_pow(c, (n - 1) / 3, n);
                if w != 1 {
                    if curve.mul(gen, w) == psi_g {
                        lam = w;
                        break;
                    }
                    let w2 = mod_mul(w, w, n);
                    if curve.mul(gen, w2) == psi_g {
                        lam = w2;
                        break;
                    }
                }
            }
            if lam != 0 {
                return (curve, n, gen, omega, lam);
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct ColdElkiesCurve {
    pub bits: u32,
    pub curve: CurveFp,
    pub order: u64,
    pub trace: i64,
    pub generator: Point,
    pub ell: u64,
    pub rat_isogenies: Vec<VeluIsogeny>,
    pub rat_duals: Vec<DualVeluIsogeny>,
    pub multihop_chain: Vec<VeluIsogeny>,
}

/// Generate a cold prime-order ordinary curve (j != 0, 1728) that admits at least one rational
/// Elkies ell-isogeny (ell in {3, 5, 7, 11}) with verified dual AND a non-backtracking 3-hop chain.
pub fn generate_cold_elkies_curve(
    bits: u32,
    rng: &mut SplitMix64,
    cz_rng: &mut SplitMix64,
) -> ColdElkiesCurve {
    loop {
        let p = generate_prime_in_bits(bits, 1, 0, rng);
        for _ in 0..80 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let Some(curve) = CurveFp::new(p, a, b) else {
                continue;
            };
            let j = curve.j_invariant();
            if j == 0 || j == (1728 % p) {
                continue;
            }
            let n = curve.count_points();
            if n == p || n == p + 1 || !is_prime_u64(n) {
                continue;
            }
            let trace = (p as i64) + 1 - (n as i64);
            // Try Elkies primes in {3, 5, 7, 11}; require at least 1 rational isogeny with exact dual
            // AND a non-backtracking 3-hop rational chain (using a horizontal Elkies prime in {5, 7, 11}).
            let mut chosen: Option<(u64, Vec<VeluIsogeny>, Vec<DualVeluIsogeny>)> = None;
            for &ell in &[3u64, 5, 7, 11] {
                if p == ell || n == ell {
                    continue;
                }
                let disc_mod = {
                    let t_m = trace.rem_euclid(ell as i64) as u64;
                    let p_m = p % ell;
                    mod_sub(mod_mul(t_m, t_m, ell), mod_mul(4 % ell, p_m, ell), ell)
                };
                if legendre_symbol(disc_mod, ell) == -1 {
                    continue;
                }
                let isos = find_rational_isogenies(curve, n, ell, cz_rng);
                if isos.is_empty() {
                    continue;
                }
                let mut duals = Vec::with_capacity(isos.len());
                let mut all_ok = true;
                for iso in &isos {
                    if let Some(d) = find_dual_isogeny(iso, n, cz_rng) {
                        duals.push(d);
                    } else {
                        all_ok = false;
                        break;
                    }
                }
                if all_ok {
                    chosen = Some((ell, isos, duals));
                    break;
                }
            }
            let Some((ell, rat_isogenies, rat_duals)) = chosen else {
                continue;
            };

            // Build a non-backtracking 3-hop chain from E_0 using horizontal Elkies prime (or ell itself)
            let mut chain_opt = None;
            for &hop_ell in &[ell, 5u64, 7, 11] {
                if p == hop_ell || n == hop_ell {
                    continue;
                }
                let disc_mod = {
                    let t_m = trace.rem_euclid(hop_ell as i64) as u64;
                    let p_m = p % hop_ell;
                    mod_sub(
                        mod_mul(t_m, t_m, hop_ell),
                        mod_mul(4 % hop_ell, p_m, hop_ell),
                        hop_ell,
                    )
                };
                if legendre_symbol(disc_mod, hop_ell) != 1 {
                    continue;
                }
                let mut chain = Vec::with_capacity(3);
                let mut cur_curve = curve;
                let mut prev_j: Option<u64> = None;
                let mut ok = true;
                for _ in 0..3 {
                    let step_isos = find_rational_isogenies(cur_curve, n, hop_ell, cz_rng);
                    let cur_j = cur_curve.j_invariant();
                    let next_iso = step_isos.into_iter().find(|iso| {
                        let nj = iso.codomain.j_invariant();
                        prev_j != Some(nj) && nj != cur_j
                    });
                    if let Some(iso) = next_iso {
                        prev_j = Some(cur_j);
                        cur_curve = iso.codomain;
                        chain.push(iso);
                    } else {
                        ok = false;
                        break;
                    }
                }
                if ok && chain.len() == 3 {
                    chain_opt = Some(chain);
                    break;
                }
            }
            let Some(multihop_chain) = chain_opt else {
                continue;
            };
            let generator = find_generator_prime_order(curve, n, rng);
            return ColdElkiesCurve {
                bits,
                curve,
                order: n,
                trace,
                generator,
                ell,
                rat_isogenies,
                rat_duals,
                multihop_chain,
            };
        }
    }
}

// ============================================================================
// 11. Statistical Probes (ROC-AUC, Miller-Madow MI_bc, Welch Z, OLS)
// ============================================================================

/// Compute ROC-AUC for predicting binary label `y in {0, 1}` from `score` and exact Mann-Whitney Z.
pub fn roc_auc_and_z(scores: &[u64], labels: &[u8]) -> (f64, f64) {
    let n = scores.len();
    assert_eq!(n, labels.len());
    let mut pairs: Vec<(u64, u8)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by_key(|&(s, _)| s);
    let mut n1 = 0u64;
    let mut n0 = 0u64;
    for &(_, l) in &pairs {
        if l == 1 {
            n1 += 1;
        } else {
            n0 += 1;
        }
    }
    if n0 == 0 || n1 == 0 {
        return (0.5, 0.0);
    }
    // Average ranks for ties
    let mut rank_sum_1 = 0.0f64;
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for item in &pairs[i..j] {
            if item.1 == 1 {
                rank_sum_1 += avg_rank;
            }
        }
        i = j;
    }
    let u1 = rank_sum_1 - (n1 as f64) * ((n1 + 1) as f64) * 0.5;
    let auc = u1 / ((n0 as f64) * (n1 as f64));
    let mu = 0.5 * (n0 as f64) * (n1 as f64);
    let sigma = ((n0 as f64) * (n1 as f64) * ((n0 + n1 + 1) as f64) / 12.0).sqrt();
    let z = if sigma > 0.0 { (u1 - mu) / sigma } else { 0.0 };
    (auc, z)
}

/// Miller-Madow bias-corrected mutual information (in bits) using equal-frequency quantile bins.
pub fn mutual_info_bc_bits(xs: &[u64], ys: &[u64], bins: usize) -> f64 {
    let n = xs.len();
    assert_eq!(n, ys.len());
    if n == 0 || bins <= 1 {
        return 0.0;
    }
    let to_bins = |vals: &[u64]| -> Vec<usize> {
        let mut idx: Vec<usize> = (0..n).collect();
        idx.sort_by_key(|&i| vals[i]);
        let mut b = vec![0usize; n];
        for (rank, &orig) in idx.iter().enumerate() {
            b[orig] = (rank * bins) / n;
        }
        b
    };
    let bx = to_bins(xs);
    let by = to_bins(ys);
    let mut joint = vec![vec![0usize; bins]; bins];
    let mut mx = vec![0usize; bins];
    let mut my = vec![0usize; bins];
    for i in 0..n {
        joint[bx[i]][by[i]] += 1;
        mx[bx[i]] += 1;
        my[by[i]] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0f64;
    let mut nonzero_cells = 0usize;
    for i in 0..bins {
        for j in 0..bins {
            let c = joint[i][j];
            if c > 0 {
                nonzero_cells += 1;
                let pxy = (c as f64) / nf;
                let px = (mx[i] as f64) / nf;
                let py = (my[j] as f64) / nf;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let nx_nz = mx.iter().filter(|&&c| c > 0).count();
    let ny_nz = my.iter().filter(|&&c| c > 0).count();
    let dof = (nonzero_cells as i64) - (nx_nz as i64) - (ny_nz as i64) + 1;
    let mm_corr = if dof > 0 {
        (dof as f64) / (2.0 * nf * std::f64::consts::LN_2)
    } else {
        0.0
    };
    mi - mm_corr
}

pub fn pearson_r_and_z(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxy = 0.0;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxy += dx * dy;
        sxx += dx * dx;
        syy += dy * dy;
    }
    if sxx <= 0.0 || syy <= 0.0 {
        return (0.0, 0.0);
    }
    let r = (sxy / (sxx * syy).sqrt()).clamp(-0.999_999, 0.999_999);
    let z = 0.5 * ((1.0 + r) / (1.0 - r)).ln() * (n - 3.0).max(1.0).sqrt();
    (r, z)
}

pub fn welch_z(a: &[f64], b: &[f64]) -> f64 {
    let na = a.len() as f64;
    let nb = b.len() as f64;
    let ma = a.iter().sum::<f64>() / na;
    let mb = b.iter().sum::<f64>() / nb;
    let va = a.iter().map(|&x| (x - ma).powi(2)).sum::<f64>() / (na - 1.0).max(1.0);
    let vb = b.iter().map(|&x| (x - mb).powi(2)).sum::<f64>() / (nb - 1.0).max(1.0);
    let se = (va / na + vb / nb).sqrt();
    if se <= 0.0 { 0.0 } else { (ma - mb) / se }
}

pub fn two_prop_z(k1: u64, n1: u64, k2: u64, n2: u64) -> f64 {
    let p1 = (k1 as f64) / (n1 as f64);
    let p2 = (k2 as f64) / (n2 as f64);
    let p_pool = ((k1 + k2) as f64) / ((n1 + n2) as f64);
    let se = (p_pool * (1.0 - p_pool) * (1.0 / (n1 as f64) + 1.0 / (n2 as f64))).sqrt();
    if se <= 0.0 { 0.0 } else { (p1 - p2) / se }
}

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub r2: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        sxx += (x - mx).powi(2);
        sxy += (x - mx) * (y - my);
        syy += (y - my).powi(2);
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let rss: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| (y - (intercept + slope * x)).powi(2))
        .sum();
    let r2 = if syy > 0.0 { 1.0 - rss / syy } else { 1.0 };
    let se = if n > 2.0 && sxx > 0.0 {
        (rss / (n - 2.0) / sxx).sqrt()
    } else {
        0.0
    };
    let t_crit = 1.96;
    OlsFit {
        slope,
        intercept,
        ci95_lo: slope - t_crit * se,
        ci95_hi: slope + t_crit * se,
        r2,
    }
}

// ============================================================================
// 12. Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cremona_hecke_eigenforms_and_commutativity() {
        for c in &CREMONA_12 {
            let (traces, a) = build_hecke_q_expansion(c, 97, 60 * 49);
            for &(p, ap) in &traces {
                if !c.conductor.is_multiple_of(p) {
                    assert!(
                        ap * ap <= 4 * (p as i64),
                        "Ramanujan failed on {} p={}",
                        c.label,
                        p
                    );
                }
            }
            for &ell in &[2usize, 3, 5, 7] {
                if c.conductor.is_multiple_of(ell as u64) {
                    continue;
                }
                let t_f = apply_hecke_t_ell(&a, ell, 60);
                let a_ell = a[ell];
                for n in 1..=60 {
                    assert_eq!(t_f[n], a_ell * a[n], "T_{} eigenform failed on {}", ell, c.label);
                }
            }
            for &l1 in &[2usize, 3, 5, 7] {
                for &l2 in &[2usize, 3, 5, 7] {
                    if c.conductor.is_multiple_of(l1 as u64) || c.conductor.is_multiple_of(l2 as u64) {
                        continue;
                    }
                    let t2_f = apply_hecke_t_ell(&a, l2, 60 * l1);
                    let t1_t2_f = apply_hecke_t_ell(&t2_f, l1, 60);
                    let t1_f = apply_hecke_t_ell(&a, l1, 60 * l2);
                    let t2_t1_f = apply_hecke_t_ell(&t1_f, l2, 60);
                    assert_eq!(t1_t2_f, t2_t1_f);
                }
            }
        }
    }

    #[test]
    fn test_brandt_matrices_mass_and_commutativity() {
        let mut rng = SplitMix64::new(12345);
        for &p in &[37u64, 43, 47, 53, 59, 67] {
            let br = compute_brandt_matrices(p, &mut rng);
            assert!(br.mass_exact, "mass failed for p={}", p);
            assert!(br.b2_row_sums_ok, "B(2) row sums failed for p={}", p);
            assert!(br.b3_row_sums_ok, "B(3) row sums failed for p={}", p);
            assert!(br.b2_detailed_balance_ok, "B(2) DB failed for p={}", p);
            assert!(br.b3_detailed_balance_ok, "B(3) DB failed for p={}", p);
            assert!(br.b2_b3_commute, "B(2)B(3)!=B(3)B(2) for p={}", p);
        }
    }

    #[test]
    fn test_velu_ordinary_isogeny_and_dual() {
        let mut rng = SplitMix64::new(98765);
        for &ell in &[2u64, 3, 5] {
            let (curve, n, phi, dual) = generate_ordinary_curve_with_ell_torsion(13, ell, &mut rng);
            assert_eq!(phi.codomain.count_points(), n);
            for _ in 0..20 {
                let pt = curve.random_point(&mut rng);
                let q = curve.random_point(&mut rng);
                assert_eq!(phi.eval(curve.add(pt, q)), phi.codomain.add(phi.eval(pt), phi.eval(q)));
                assert_eq!(dual.eval(phi.eval(pt)), curve.mul(pt, ell));
            }
        }
    }

    #[test]
    fn test_cold_elkies_and_rho_parity() {
        let mut rng = SplitMix64::new(20261225);
        let mut cz_rng = SplitMix64::new(20261226);
        let cold = generate_cold_elkies_curve(13, &mut rng, &mut cz_rng);
        let phi = &cold.rat_isogenies[0];
        let dual = &cold.rat_duals[0];
        assert_eq!(phi.codomain.count_points(), cold.order);
        let k = 1 + rng.gen_range(cold.order - 1);
        let q = cold.curve.mul(cold.generator, k);
        assert_eq!(phi.eval(q), phi.codomain.mul(phi.eval(cold.generator), k));
        assert_eq!(dual.eval(phi.eval(q)), cold.curve.mul(q, cold.ell));

        let r0 = pollard_rho_w16(cold.curve, cold.order, cold.generator, q, RhoEquivMode::Negation, 77);
        assert!(r0.verified && r0.recovered_k == k && r0.working_bytes < 1024);
        let r1 = pollard_rho_w16(
            phi.codomain,
            cold.order,
            phi.eval(cold.generator),
            phi.eval(q),
            RhoEquivMode::Negation,
            88,
        );
        assert!(r1.verified && r1.recovered_k == k && r1.working_bytes < 1024);
    }

    #[test]
    fn test_cm_j0_six_orbit_rho() {
        let mut rng = SplitMix64::new(424242);
        let (curve, n, gen, omega, lam) = generate_cm_j0_prime_order_curve(13, &mut rng);
        let k = 1 + rng.gen_range(n - 1);
        let q = curve.mul(gen, k);
        let psi_q = Point::new(mod_mul(q.x, omega, curve.p), q.y);
        assert_eq!(psi_q, curve.mul(gen, mod_mul(lam, k, n)));
        let mode = RhoEquivMode::CmSixOrbit {
            omega,
            omega2: mod_mul(omega, omega, curve.p),
            lambda: lam,
            lambda2: mod_mul(lam, lam, n),
        };
        let res = pollard_rho_w16(curve, n, gen, q, mode, 101);
        assert!(res.verified && res.recovered_k == k);
    }
}
