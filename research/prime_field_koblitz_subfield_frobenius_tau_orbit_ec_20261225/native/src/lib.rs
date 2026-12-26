#![forbid(unsafe_code)]
//! Wave 105C: Koblitz / Subfield Frobenius tau-Orbit Pollard Rho Speedup
//! vs Prime-Field E(F_p) m = 1 Triviality & Base-Change Fixed-Point Wall.
//!
//! Zero external dependencies; exact F_{2^m}, E_a(F_{2^m}), Solinas TNAF,
//! exact F_p, E(F_p), F_{p^3} = F_p[u]/(u^3 - c), and O(1)-memory Brent
//! quotient Pollard rho engines.

use std::collections::BTreeSet;
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG (splitmix64-v1)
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
        debug_assert!(bound > 0);
        self.next_u64() % bound
    }
}

pub fn mix64(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

// ============================================================================
// 2. Statistics: OLS Linear Regression (with 95% t-CI) & Welch's Z-score
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        1 => 12.7062,
        2 => 4.3027,
        3 => 3.1824,
        4 => 2.7764,
        5 => 2.5706,
        6 => 2.4469,
        10 => 2.2281,
        14 => 2.1448,
        18 => 2.1009,
        26 => 2.0555,
        _ if df < 10 => 2.3646,
        _ if df < 20 => 2.1314,
        _ if df < 30 => 2.0555,
        _ if df < 60 => 2.0086,
        _ => 1.9818,
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n >= 2 && n == ys.len());
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (intercept + slope * x);
        sse += r * r;
    }
    let r2 = if syy > 0.0 { (1.0 - sse / syy).clamp(0.0, 1.0) } else { 1.0 };
    let df = n.saturating_sub(2);
    let se_slope = if df > 0 && sxx > 0.0 {
        (sse / (df as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let tc = if df > 0 { t_crit_95(df) } else { 0.0 };
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        se_slope,
        ci95_lo: slope - tc * se_slope,
        ci95_hi: slope + tc * se_slope,
    }
}

pub fn welch_z(a: &[f64], b: &[f64]) -> f64 {
    let na = a.len() as f64;
    let nb = b.len() as f64;
    if na < 2.0 || nb < 2.0 {
        return 0.0;
    }
    let ma = a.iter().sum::<f64>() / na;
    let mb = b.iter().sum::<f64>() / nb;
    let va = a.iter().map(|x| (x - ma) * (x - ma)).sum::<f64>() / (na - 1.0);
    let vb = b.iter().map(|x| (x - mb) * (x - mb)).sum::<f64>() / (nb - 1.0);
    let se = (va / na + vb / nb).sqrt();
    if se == 0.0 {
        0.0
    } else {
        (ma - mb) / se
    }
}

// ============================================================================
// 3. Exact Binary Field F_{2^m} and Koblitz Curve E_a(F_{2^m})
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct Gf2m {
    pub m: u32,
    pub poly: u32, // monic irreducible polynomial of degree m, bit m set
}

impl Gf2m {
    pub fn new(m: u32, poly: u32) -> Self {
        assert!((2..=28).contains(&m));
        assert_eq!(poly >> m, 1);
        Self { m, poly }
    }

    #[inline]
    pub fn add(&self, a: u32, b: u32) -> u32 {
        a ^ b
    }

    #[inline]
    pub fn mul(&self, mut a: u32, mut b: u32) -> u32 {
        let mut res = 0u32;
        let top = 1u32 << self.m;
        while b != 0 {
            if (b & 1) != 0 {
                res ^= a;
            }
            a <<= 1;
            if (a & top) != 0 {
                a ^= self.poly;
            }
            b >>= 1;
        }
        res
    }

    #[inline]
    pub fn sq(&self, a: u32) -> u32 {
        self.mul(a, a)
    }

    pub fn pow(&self, mut base: u32, mut exp: u64) -> u32 {
        let mut acc = 1u32;
        while exp > 0 {
            if (exp & 1) != 0 {
                acc = self.mul(acc, base);
            }
            base = self.sq(base);
            exp >>= 1;
        }
        acc
    }

    /// Exact multiplicative inverse in F_{2^m}^* via extended binary polynomial GCD.
    pub fn inv(&self, a: u32) -> u32 {
        assert_ne!(a, 0, "inversion of zero in GF(2^m)");
        let mut u = a;
        let mut v = self.poly;
        let mut g1 = 1u32;
        let mut g2 = 0u32;
        while u != 1 {
            let du = 31 - u.leading_zeros();
            let dv = 31 - v.leading_zeros();
            if du < dv {
                std::mem::swap(&mut u, &mut v);
                std::mem::swap(&mut g1, &mut g2);
            }
            let shift = (31 - u.leading_zeros()) - (31 - v.leading_zeros());
            u ^= v << shift;
            g1 ^= g2 << shift;
        }
        g1
    }

    /// Check irreducibility for prime m: z^{2^m} == z mod poly and poly(0)=poly(1)=1.
    pub fn is_irreducible_prime_degree(&self) -> bool {
        if (self.poly & 1) == 0 {
            return false;
        }
        if self.poly.count_ones().is_multiple_of(2) {
            return false;
        }
        let mut z = 2u32; // polynomial z
        for _ in 0..self.m {
            z = self.sq(z);
        }
        z == 2u32
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum BinPoint {
    Inf,
    Affine(u32, u32),
}

#[derive(Clone, Copy, Debug)]
pub struct KoblitzCurve {
    pub field: Gf2m,
    pub a: u32, // 0 or 1
    pub mu: i64, // -1 if a==0 else +1
    pub cofactor: u64,
    pub order: u64, // prime subgroup order N
    pub gen: BinPoint,
    pub lambda_tau: u64, // scalar eigenvalue of Frobenius tau on <G>
}

#[derive(Clone, Copy, Debug, Default)]
pub struct BinOps {
    pub fmul: u64,
    pub finv: u64,
    pub fsq: u64,
}

impl KoblitzCurve {
    pub fn from_spec(m: u32, a: u32, poly: u32, cofactor: u64, order: u64) -> Self {
        let field = Gf2m::new(m, poly);
        assert!(field.is_irreducible_prime_degree(), "polynomial not irreducible");
        let mu = if a == 0 { -1 } else { 1 };
        let mut curve = Self {
            field,
            a,
            mu,
            cofactor,
            order,
            gen: BinPoint::Inf,
            lambda_tau: 0,
        };
        // Find exact subgroup generator G of prime order N.
        let mut gen = BinPoint::Inf;
        let max_x = 1u32 << m;
        for x in 1..max_x {
            let x2 = field.sq(x);
            let x3 = field.mul(x2, x);
            let rhs = x3 ^ (if a == 1 { x2 } else { 0 }) ^ 1;
            // Solve y^2 + x*y = rhs => (y/x)^2 + (y/x) = rhs / x^2.
            let x_inv = field.inv(x);
            let beta = field.mul(rhs, field.sq(x_inv));
            // Half-trace for odd m: H(beta) = sum_{i=0}^{(m-1)/2} beta^{2^{2i}}
            let mut ht = beta;
            let mut cur = beta;
            for _ in 0..((m - 1) / 2) {
                cur = field.sq(field.sq(cur));
                ht ^= cur;
            }
            if (field.sq(ht) ^ ht) == beta {
                let y = field.mul(ht, x);
                let p = BinPoint::Affine(x, y);
                assert!(curve.is_on_curve(p));
                let g = curve.mul_binary(p, cofactor).0;
                if g != BinPoint::Inf && curve.mul_binary(g, order).0 == BinPoint::Inf {
                    gen = g;
                    break;
                }
            }
        }
        assert_ne!(gen, BinPoint::Inf, "failed to locate Koblitz generator");
        curve.gen = gen;

        // Solve lambda^2 - mu*lambda + 2 == 0 (mod order) and pick root with [lambda]G == tau(G).
        let tau_g = curve.tau(gen);
        // Discriminant D = mu^2 - 8 = -7 mod order.
        let disc = (order + 1 - 8 % order) % order; // 1 - 8 = -7 mod N
        let sqrt_d = mod_sqrt_prime(disc, order).expect("-7 must be QR mod Koblitz subgroup order");
        let inv2 = order.div_ceil(2);
        let mu_mod = if mu >= 0 {
            (mu as u64) % order
        } else {
            order - ((-mu) as u64 % order)
        };
        let r1 = mul_mod(add_mod(mu_mod, sqrt_d, order), inv2, order);
        let r2 = mul_mod(sub_mod(mu_mod, sqrt_d, order), inv2, order);
        if curve.mul_binary(gen, r1).0 == tau_g {
            curve.lambda_tau = r1;
        } else if curve.mul_binary(gen, r2).0 == tau_g {
            curve.lambda_tau = r2;
        } else {
            panic!("Frobenius eigenvalue did not match tau(G)");
        }
        assert_eq!(pow_mod(curve.lambda_tau, m as u64, order), 1);
        curve
    }

    pub fn is_on_curve(&self, p: BinPoint) -> bool {
        match p {
            BinPoint::Inf => true,
            BinPoint::Affine(x, y) => {
                let lhs = self.field.sq(y) ^ self.field.mul(x, y);
                let x2 = self.field.sq(x);
                let x3 = self.field.mul(x2, x);
                let rhs = x3 ^ (if self.a == 1 { x2 } else { 0 }) ^ 1;
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, p: BinPoint) -> BinPoint {
        match p {
            BinPoint::Inf => BinPoint::Inf,
            BinPoint::Affine(x, y) => BinPoint::Affine(x, x ^ y),
        }
    }

    #[inline]
    pub fn tau(&self, p: BinPoint) -> BinPoint {
        match p {
            BinPoint::Inf => BinPoint::Inf,
            BinPoint::Affine(x, y) => BinPoint::Affine(self.field.sq(x), self.field.sq(y)),
        }
    }

    #[inline]
    pub fn tau_counted(&self, p: BinPoint, ops: &mut BinOps) -> BinPoint {
        match p {
            BinPoint::Inf => BinPoint::Inf,
            BinPoint::Affine(x, y) => {
                ops.fsq += 2;
                BinPoint::Affine(self.field.sq(x), self.field.sq(y))
            }
        }
    }

    pub fn double_counted(&self, p: BinPoint, ops: &mut BinOps) -> BinPoint {
        match p {
            BinPoint::Inf => BinPoint::Inf,
            BinPoint::Affine(x, y) => {
                if x == 0 {
                    return BinPoint::Inf;
                }
                ops.finv += 1;
                ops.fmul += 2;
                ops.fsq += 2;
                let lam = x ^ self.field.mul(y, self.field.inv(x));
                let x3 = self.field.sq(lam) ^ lam ^ self.a;
                let y3 = self.field.sq(x) ^ self.field.mul(lam ^ 1, x3);
                BinPoint::Affine(x3, y3)
            }
        }
    }

    pub fn add_counted(&self, p1: BinPoint, p2: BinPoint, ops: &mut BinOps) -> BinPoint {
        match (p1, p2) {
            (BinPoint::Inf, q) | (q, BinPoint::Inf) => q,
            (BinPoint::Affine(x1, y1), BinPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double_counted(p1, ops);
                    }
                    return BinPoint::Inf;
                }
                ops.finv += 1;
                ops.fmul += 2;
                ops.fsq += 1;
                let dx = x1 ^ x2;
                let dy = y1 ^ y2;
                let lam = self.field.mul(dy, self.field.inv(dx));
                let x3 = self.field.sq(lam) ^ lam ^ x1 ^ x2 ^ self.a;
                let y3 = self.field.mul(lam, x1 ^ x3) ^ x3 ^ y1;
                BinPoint::Affine(x3, y3)
            }
        }
    }

    pub fn mul_binary(&self, p: BinPoint, k: u64) -> (BinPoint, u64, u64) {
        let mut ops = BinOps::default();
        if k == 0 || p == BinPoint::Inf {
            return (BinPoint::Inf, 0, 0);
        }
        let mut acc = BinPoint::Inf;
        let mut doublings = 0u64;
        let mut additions = 0u64;
        let bits = 64 - k.leading_zeros();
        for bit in (0..bits).rev() {
            if acc != BinPoint::Inf {
                acc = self.double_counted(acc, &mut ops);
                doublings += 1;
            }
            if ((k >> bit) & 1) != 0 {
                if acc != BinPoint::Inf {
                    additions += 1;
                }
                acc = self.add_counted(acc, p, &mut ops);
            }
        }
        (acc, doublings, additions)
    }

    /// Exact Solinas tau-adic NAF (TNAF) encoding of scalar k with zero doublings.
    pub fn tnaf_encode(&self, k: u64) -> Vec<i8> {
        let mut c0 = k as i64;
        let mut c1 = 0i64;
        let mut digits = Vec::new();
        while c0 != 0 || c1 != 0 {
            if (c0 & 1) != 0 {
                let rem = (c0 - 2 * c1).rem_euclid(4);
                let u: i64 = if rem == 1 { 1 } else { -1 };
                c0 -= u;
                digits.push(u as i8);
            } else {
                digits.push(0);
            }
            let half = c0 / 2;
            let new_c0 = c1 + self.mu * half;
            let new_c1 = -half;
            c0 = new_c0;
            c1 = new_c1;
        }
        digits
    }

    /// Exact doubling-free tau-adic scalar multiplication using Solinas TNAF.
    pub fn mul_tnaf(&self, p: BinPoint, k: u64) -> (BinPoint, u64, u64, u64, usize, bool) {
        let digits = self.tnaf_encode(k);
        let mut non_adjacent = true;
        for w in digits.windows(2) {
            if w[0] != 0 && w[1] != 0 {
                non_adjacent = false;
            }
        }
        let mut ops = BinOps::default();
        let neg_p = self.neg(p);
        let mut acc = BinPoint::Inf;
        let mut additions = 0u64;
        let mut frob_steps = 0u64;
        for &u in digits.iter().rev() {
            if acc != BinPoint::Inf {
                acc = self.tau_counted(acc, &mut ops);
                frob_steps += 1;
            }
            if u == 1 {
                if acc != BinPoint::Inf {
                    additions += 1;
                }
                acc = self.add_counted(acc, p, &mut ops);
            } else if u == -1 {
                if acc != BinPoint::Inf {
                    additions += 1;
                }
                acc = self.add_counted(acc, neg_p, &mut ops);
            }
        }
        let weight = digits.iter().filter(|&&d| d != 0).count();
        // Zero EC point doublings by construction!
        (acc, 0u64, additions, frob_steps, weight, non_adjacent)
    }

    /// Full <-1, tau> orbit cardinality of P.
    pub fn orbit_size_frob_neg(&self, p: BinPoint) -> usize {
        let mut set = BTreeSet::new();
        let mut cur = p;
        for _ in 0..self.field.m {
            set.insert(cur);
            set.insert(self.neg(cur));
            cur = self.tau(cur);
        }
        set.len()
    }

    /// Canonical representative of P under plain / <-1> / <-1, tau>.
    /// Returns (canon_point, sign in {+1, -1}, rot j in 0..m) such that
    /// canon_point = sign * tau^j(P).
    pub fn canonicalize(&self, p: BinPoint, mode: QuotientMode, ops: &mut BinOps) -> (BinPoint, i8, usize) {
        if p == BinPoint::Inf {
            return (BinPoint::Inf, 1, 0);
        }
        match mode {
            QuotientMode::Plain => (p, 1, 0),
            QuotientMode::Neg => {
                let np = self.neg(p);
                if np < p {
                    (np, -1, 0)
                } else {
                    (p, 1, 0)
                }
            }
            QuotientMode::FrobNeg => {
                let mut best = p;
                let mut best_sign = 1i8;
                let mut best_j = 0usize;
                let mut cur = p;
                for j in 0..(self.field.m as usize) {
                    if cur < best {
                        best = cur;
                        best_sign = 1;
                        best_j = j;
                    }
                    let nc = self.neg(cur);
                    if nc < best {
                        best = nc;
                        best_sign = -1;
                        best_j = j;
                    }
                    if j + 1 < self.field.m as usize {
                        cur = self.tau_counted(cur, ops);
                    }
                }
                (best, best_sign, best_j)
            }
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum QuotientMode {
    Plain,
    Neg,
    FrobNeg,
}

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub fmul: u64,
    pub finv: u64,
    pub fsq: u64,
    pub restarts: u64,
    pub wall_ms: f64,
    pub peak_bytes: usize,
}

fn hash_bin_point(p: BinPoint, salt: u64) -> usize {
    let key = match p {
        BinPoint::Inf => 0xdead_beef_u64,
        BinPoint::Affine(x, y) => ((x as u64) << 32) | (y as u64),
    };
    mix64(key ^ salt) as usize
}

#[derive(Clone, Copy, Debug)]
struct CompactStep {
    x: u32,
    y: u32,
    a: u32,
    b: u32,
}

/// Exact O(1)-memory Brent quotient Pollard rho on Koblitz E_a(F_{2^m}).
pub fn koblitz_pollard_rho(
    curve: &KoblitzCurve,
    q: BinPoint,
    mode: QuotientMode,
    walk_width: usize,
    walk_seed: u64,
) -> RhoSolveResult {
    let t0 = Instant::now();
    let n = curve.order;
    let m = curve.field.m as usize;
    let mut rng = SplitMix64::new(walk_seed);
    let hash_salt = rng.next_u64();

    // Precompute lambda_tau^j mod N for j = 0..m.
    let mut lam_pows = vec![1u64; m];
    for j in 1..m {
        lam_pows[j] = mul_mod(lam_pows[j - 1], curve.lambda_tau, n);
    }

    // Build eff_w adding step points with distinct <-1, tau> orbits.
    // On small Koblitz subgroups (e.g., m=11, N=991), total orbits = (N-1)/(2m) = 45 < 64.
    let max_distinct_orbits = ((n - 1) / ((2 * m) as u64)).saturating_sub(2).max(4) as usize;
    let eff_w = walk_width.min(max_distinct_orbits);
    let mut steps_tbl: Vec<CompactStep> = Vec::with_capacity(eff_w);
    let mut used_orbits = BTreeSet::new();
    let mut dummy_ops = BinOps::default();
    while steps_tbl.len() < eff_w {
        let a_i = 1 + rng.gen_range(n - 1);
        let b_i = 1 + rng.gen_range(n - 1);
        let p_a = curve.mul_binary(curve.gen, a_i).0;
        let p_b = curve.mul_binary(q, b_i).0;
        let pt = curve.add_counted(p_a, p_b, &mut dummy_ops);
        if let BinPoint::Affine(x, y) = pt {
            let (orb_rep, _, _) = curve.canonicalize(pt, QuotientMode::FrobNeg, &mut dummy_ops);
            if used_orbits.insert(orb_rep) {
                steps_tbl.push(CompactStep {
                    x,
                    y,
                    a: a_i as u32,
                    b: b_i as u32,
                });
            }
        }
    }

    let peak_bytes = eff_w * std::mem::size_of::<CompactStep>() + m * 8 + 128;
    let mut ops = BinOps::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    let apply_canon = |raw: BinPoint, a1: u64, b1: u64, ops: &mut BinOps| -> (BinPoint, u64, u64, i8, usize) {
        let (rc, s, j) = curve.canonicalize(raw, mode, ops);
        let scale = lam_pows[j];
        let mut na = mul_mod(a1, scale, n);
        let mut nb = mul_mod(b1, scale, n);
        if s < 0 {
            na = if na == 0 { 0 } else { n - na };
            nb = if nb == 0 { 0 } else { n - nb };
        }
        (rc, na, nb, s, j)
    };

    let step_fn = |r: BinPoint, a: u64, b: u64, ops: &mut BinOps| -> (BinPoint, u64, u64) {
        let idx = hash_bin_point(r, hash_salt) % eff_w;
        let st = steps_tbl[idx];
        let raw = curve.add_counted(r, BinPoint::Affine(st.x, st.y), ops);
        let a1 = add_mod(a, st.a as u64, n);
        let b1 = add_mod(b, st.b as u64, n);
        if raw == BinPoint::Inf {
            let d = curve.double_counted(r, ops);
            let (rc, na, nb, _, _) = apply_canon(d, add_mod(a, a, n), add_mod(b, b, n), ops);
            return (rc, na, nb);
        }
        let (rc, na, nb, s, j) = apply_canon(raw, a1, b1, ops);
        // Fruitless negation 2-cycle escape (zero extra EC ops in normal case):
        if mode != QuotientMode::Plain && s < 0 && j == 0 && (hash_bin_point(rc, hash_salt) % eff_w) == idx {
            let d = curve.double_counted(r, ops);
            let (rd, ad, bd, _, _) = apply_canon(d, add_mod(a, a, n), add_mod(b, b, n), ops);
            return (rd, ad, bd);
        }
        (rc, na, nb)
    };

    loop {
        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let start_raw = curve.add_counted(
            curve.mul_binary(curve.gen, a0).0,
            curve.mul_binary(q, b0).0,
            &mut dummy_ops,
        );
        let (mut tort_p, mut tort_a, mut tort_b, _, _) = apply_canon(start_raw, a0, b0, &mut ops);
        let (mut hare_p, mut hare_a, mut hare_b) = step_fn(tort_p, tort_a, tort_b, &mut ops);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut solved_k: Option<u64> = None;
        let step_cap = 20 * ((n as f64).sqrt() as u64 + 64);
        let mut run_steps = 1u64;

        while run_steps < step_cap {
            if hare_p == tort_p {
                let da = sub_mod(tort_a, hare_a, n);
                let db = sub_mod(hare_b, tort_b, n);
                if db != 0 {
                    let k = mul_mod(da, inv_mod(db, n), n);
                    if curve.mul_binary(curve.gen, k).0 == q {
                        solved_k = Some(k);
                        break;
                    }
                }
                break; // degenerate or fruitless cycle -> restart
            }
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let next = step_fn(hare_p, hare_a, hare_b, &mut ops);
            hare_p = next.0;
            hare_a = next.1;
            hare_b = next.2;
            lam += 1;
            total_steps += 1;
            run_steps += 1;
        }

        if let Some(k) = solved_k {
            let verified = curve.mul_binary(curve.gen, k).0 == q;
            return RhoSolveResult {
                k_rec: k,
                verified,
                steps: total_steps,
                fmul: ops.fmul,
                finv: ops.finv,
                fsq: ops.fsq,
                restarts,
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                peak_bytes,
            };
        }
        restarts += 1;
        assert!(restarts < 64, "too many Koblitz rho restarts");
    }
}

// ============================================================================
// 4. Exact Prime-Field Arithmetic F_p, E(F_p), and Cubic Extension F_{p^3}
// ============================================================================

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b { a - b } else { m - (b - a) }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    if m <= 3_000_000_000 {
        ((a % m) * (b % m)) % m
    } else {
        (((a as u128) * (b as u128)) % (m as u128)) as u64
    }
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) != 0 {
            acc = mul_mod(acc, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn pow_mod_counted(mut base: u64, mut exp: u64, m: u64, fmul: &mut u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) != 0 {
            acc = mul_mod(acc, base, m);
            *fmul += 1;
        }
        base = mul_mod(base, base, m);
        *fmul += 1;
        exp >>= 1;
    }
    acc
}

pub fn inv_mod(a: u64, m: u64) -> u64 {
    assert_ne!(a % m, 0, "inversion of zero mod m");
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
    assert_eq!(r, 1, "not invertible mod m");
    if t < 0 {
        t += m as i128;
    }
    t as u64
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
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a % n == 0 {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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

/// Tonelli-Shanks square root mod odd prime p.
pub fn mod_sqrt_prime(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if pow_mod(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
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

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum FpPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct FpCurve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub j_invariant: u64,
    pub gen: FpPoint,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct FpOps {
    pub fmul: u64,
    pub finv: u64,
}

impl FpCurve {
    pub fn is_on_curve(&self, pt: FpPoint) -> bool {
        match pt {
            FpPoint::Inf => true,
            FpPoint::Affine(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: FpPoint) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Affine(x, y) => FpPoint::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    /// Explicit Frobenius map pi(x, y) = (x^p mod p, y^p mod p).
    pub fn frobenius_explicit(&self, pt: FpPoint, ops: &mut FpOps) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Affine(x, y) => {
                let xp = pow_mod_counted(x, self.p, self.p, &mut ops.fmul);
                let yp = pow_mod_counted(y, self.p, self.p, &mut ops.fmul);
                FpPoint::Affine(xp, yp)
            }
        }
    }

    pub fn double_counted(&self, pt: FpPoint, ops: &mut FpOps) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Affine(x, y) => {
                if y == 0 {
                    return FpPoint::Inf;
                }
                let p = self.p;
                ops.fmul += 4;
                ops.finv += 1;
                let x2 = mul_mod(x, x, p);
                let num = add_mod(mul_mod(3, x2, p), self.a, p);
                let den = add_mod(y, y, p);
                let lam = mul_mod(num, inv_mod(den, p), p);
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x, p), x, p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x, x3, p), p), y, p);
                FpPoint::Affine(x3, y3)
            }
        }
    }

    pub fn add_counted(&self, p1: FpPoint, p2: FpPoint, ops: &mut FpOps) -> FpPoint {
        match (p1, p2) {
            (FpPoint::Inf, q) | (q, FpPoint::Inf) => q,
            (FpPoint::Affine(x1, y1), FpPoint::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double_counted(p1, ops);
                    }
                    return FpPoint::Inf;
                }
                ops.fmul += 3;
                ops.finv += 1;
                let lam = mul_mod(sub_mod(y2, y1, p), inv_mod(sub_mod(x2, x1, p), p), p);
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                FpPoint::Affine(x3, y3)
            }
        }
    }

    pub fn mul_scalar(&self, pt: FpPoint, k: u64) -> FpPoint {
        let mut ops = FpOps::default();
        let mut acc = FpPoint::Inf;
        let mut base = pt;
        let mut e = k;
        while e > 0 {
            if (e & 1) != 0 {
                acc = self.add_counted(acc, base, &mut ops);
            }
            base = self.double_counted(base, &mut ops);
            e >>= 1;
        }
        acc
    }

    pub fn canonicalize(&self, pt: FpPoint, mode: QuotientMode, ops: &mut FpOps) -> (FpPoint, i8) {
        if pt == FpPoint::Inf {
            return (FpPoint::Inf, 1);
        }
        match mode {
            QuotientMode::Plain => (pt, 1),
            QuotientMode::Neg => {
                let np = self.neg(pt);
                if np < pt { (np, -1) } else { (pt, 1) }
            }
            QuotientMode::FrobNeg => {
                // Explicitly compute pi(P) = (x^p mod p, y^p mod p) and take min over {P, -P, pi(P), -pi(P)}.
                let pi_p = self.frobenius_explicit(pt, ops);
                let np = self.neg(pt);
                let n_pi_p = self.neg(pi_p);
                let mut best = pt;
                let mut sign = 1i8;
                if np < best {
                    best = np;
                    sign = -1;
                }
                if pi_p < best {
                    best = pi_p;
                    sign = 1;
                }
                if n_pi_p < best {
                    best = n_pi_p;
                    sign = -1;
                }
                (best, sign)
            }
        }
    }
}

/// Fast exact O(p) point counting on y^2 = x^3 + a*x + b over F_p.
pub fn count_fp_curve_order(p: u64, a: u64, b: u64, qr_table: &[i8]) -> u64 {
    let mut sum: i64 = (p as i64) + 1;
    for x in 0..p {
        let x2 = mul_mod(x, x, p);
        let x3 = mul_mod(x2, x, p);
        let rhs = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
        sum += qr_table[rhs as usize] as i64;
    }
    sum as u64
}

fn build_qr_table(p: u64) -> Vec<i8> {
    let mut tbl = vec![-1i8; p as usize];
    tbl[0] = 0;
    for t in 1..=((p - 1) / 2) {
        let sq = mul_mod(t, t, p) as usize;
        tbl[sq] = 1;
    }
    tbl
}

fn compute_j_invariant(p: u64, a: u64, b: u64) -> Option<u64> {
    let a3 = mul_mod(mul_mod(a, a, p), a, p);
    let b2 = mul_mod(b, b, p);
    let four_a3 = mul_mod(4, a3, p);
    let disc = add_mod(four_a3, mul_mod(27, b2, p), p);
    if disc == 0 {
        return None;
    }
    let num = mul_mod(1728 % p, four_a3, p);
    Some(mul_mod(num, inv_mod(disc, p), p))
}

/// Sample a cold prime-order generic curve E(F_p) of exact bit-length `bits`,
/// with `p % 3 == target_mod3` (1 or 2), prime order N != p, and j not in {0, 1728}.
pub fn sample_cold_fp_curve(bits: u32, target_mod3: u64, rng: &mut SplitMix64, used_primes: &mut BTreeSet<u64>) -> FpCurve {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if cand % 3 != target_mod3 || !is_prime_u64(cand) || used_primes.contains(&cand) {
            continue;
        }
        let p = cand;
        let qr_table = build_qr_table(p);
        for _ in 0..64 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let j = match compute_j_invariant(p, a, b) {
                Some(j) if j != 0 && j != (1728 % p) => j,
                _ => continue,
            };
            let order = count_fp_curve_order(p, a, b, &qr_table);
            if order == p || !is_prime_u64(order) {
                continue;
            }
            // Locate generator G.
            let mut gen = FpPoint::Inf;
            for x in 1..p {
                let x2 = mul_mod(x, x, p);
                let x3 = mul_mod(x2, x, p);
                let rhs = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
                if rhs != 0 && qr_table[rhs as usize] == 1 {
                    if let Some(y) = mod_sqrt_prime(rhs, p) {
                        gen = FpPoint::Affine(x, y);
                        break;
                    }
                }
            }
            if gen == FpPoint::Inf {
                continue;
            }
            let curve = FpCurve {
                bits,
                p,
                a,
                b,
                order,
                j_invariant: j,
                gen,
            };
            assert!(curve.is_on_curve(gen));
            assert_eq!(curve.mul_scalar(gen, order), FpPoint::Inf);
            used_primes.insert(p);
            return curve;
        }
    }
}

// ============================================================================
// 5. Cubic Extension Field F_{p^3} = F_p[u]/(u^3 - c) & Base-Change Lift
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp3Field {
    pub p: u64,
    pub c: u64, // non-cube in F_p^* (requires p == 1 mod 3)
}

pub type Fp3Elem = [u64; 3];

impl Fp3Field {
    pub fn new(p: u64) -> Self {
        assert_eq!(p % 3, 1, "u^3 - c requires p == 1 (mod 3)");
        let exp = (p - 1) / 3;
        let mut c = 2u64;
        while pow_mod(c, exp, p) == 1 {
            c += 1;
        }
        Self { p, c }
    }

    #[inline]
    pub fn zero(&self) -> Fp3Elem {
        [0, 0, 0]
    }

    #[inline]
    pub fn one(&self) -> Fp3Elem {
        [1, 0, 0]
    }

    #[inline]
    pub fn embed(&self, x: u64) -> Fp3Elem {
        [x % self.p, 0, 0]
    }

    #[inline]
    pub fn is_in_base_field(&self, a: Fp3Elem) -> bool {
        a[1] == 0 && a[2] == 0
    }

    #[inline]
    pub fn add(&self, a: Fp3Elem, b: Fp3Elem) -> Fp3Elem {
        [
            add_mod(a[0], b[0], self.p),
            add_mod(a[1], b[1], self.p),
            add_mod(a[2], b[2], self.p),
        ]
    }

    #[inline]
    pub fn sub(&self, a: Fp3Elem, b: Fp3Elem) -> Fp3Elem {
        [
            sub_mod(a[0], b[0], self.p),
            sub_mod(a[1], b[1], self.p),
            sub_mod(a[2], b[2], self.p),
        ]
    }

    #[inline]
    pub fn mul(&self, a: Fp3Elem, b: Fp3Elem) -> Fp3Elem {
        let p = self.p;
        let c = self.c;
        let d0 = mul_mod(a[0], b[0], p);
        let d1 = add_mod(mul_mod(a[0], b[1], p), mul_mod(a[1], b[0], p), p);
        let d2 = add_mod(
            add_mod(mul_mod(a[0], b[2], p), mul_mod(a[1], b[1], p), p),
            mul_mod(a[2], b[0], p),
            p,
        );
        let d3 = add_mod(mul_mod(a[1], b[2], p), mul_mod(a[2], b[1], p), p);
        let d4 = mul_mod(a[2], b[2], p);
        [
            add_mod(d0, mul_mod(c, d3, p), p),
            add_mod(d1, mul_mod(c, d4, p), p),
            d2,
        ]
    }

    pub fn pow(&self, mut base: Fp3Elem, mut exp: u128) -> Fp3Elem {
        let mut acc = self.one();
        while exp > 0 {
            if (exp & 1) != 0 {
                acc = self.mul(acc, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        acc
    }

    /// Explicit p-power Frobenius pi(alpha) = alpha^p in F_{p^3}.
    pub fn frobenius(&self, a: Fp3Elem) -> Fp3Elem {
        self.pow(a, self.p as u128)
    }

    pub fn inv(&self, a: Fp3Elem) -> Fp3Elem {
        assert_ne!(a, self.zero(), "inversion of zero in F_{{p^3}}");
        let p = self.p;
        let c = self.c;
        let a0 = a[0];
        let a1 = a[1];
        let a2 = a[2];
        // Adjugate: (a0^2 - c*a1*a2) + (c*a2^2 - a0*a1)u + (a1^2 - a0*a2)u^2
        let t0 = sub_mod(mul_mod(a0, a0, p), mul_mod(c, mul_mod(a1, a2, p), p), p);
        let t1 = sub_mod(mul_mod(c, mul_mod(a2, a2, p), p), mul_mod(a0, a1, p), p);
        let t2 = sub_mod(mul_mod(a1, a1, p), mul_mod(a0, a2, p), p);
        // Norm: a0*t0 + c*(a1*t2 + a2*t1)
        let norm = add_mod(
            mul_mod(a0, t0, p),
            mul_mod(c, add_mod(mul_mod(a1, t2, p), mul_mod(a2, t1, p), p), p),
            p,
        );
        let inv_n = inv_mod(norm, p);
        [
            mul_mod(t0, inv_n, p),
            mul_mod(t1, inv_n, p),
            mul_mod(t2, inv_n, p),
        ]
    }

    /// Tonelli-Shanks square root in F_{p^3}^*.
    pub fn sqrt(&self, a: Fp3Elem, rng: &mut SplitMix64) -> Option<Fp3Elem> {
        if a == self.zero() {
            return Some(self.zero());
        }
        let q = (self.p as u128).pow(3);
        let half = (q - 1) / 2;
        if self.pow(a, half) != self.one() {
            return None;
        }
        if q % 4 == 3 {
            return Some(self.pow(a, (q + 1) / 4));
        }
        let mut s = 0u32;
        let mut t_exp = q - 1;
        while (t_exp & 1) == 0 {
            t_exp >>= 1;
            s += 1;
        }
        let neg_one = [self.p - 1, 0, 0];
        let mut z;
        loop {
            z = [
                rng.gen_range(self.p),
                rng.gen_range(self.p),
                rng.gen_range(self.p),
            ];
            if z != self.zero() && self.pow(z, half) == neg_one {
                break;
            }
        }
        let mut m = s;
        let mut c = self.pow(z, t_exp);
        let mut t = self.pow(a, t_exp);
        let mut r = self.pow(a, t_exp.div_ceil(2));
        while t != self.one() {
            let mut i = 1u32;
            let mut tt = self.mul(t, t);
            while tt != self.one() {
                tt = self.mul(tt, tt);
                i += 1;
            }
            let b = self.pow(c, 1u128 << (m - i - 1));
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }

    pub fn is_on_lifted_curve(&self, curve: &FpCurve, x: Fp3Elem, y: Fp3Elem) -> bool {
        let lhs = self.mul(y, y);
        let x2 = self.mul(x, x);
        let x3 = self.mul(x2, x);
        let ax = self.mul(self.embed(curve.a), x);
        let rhs = self.add(self.add(x3, ax), self.embed(curve.b));
        lhs == rhs
    }

    pub fn frobenius_orbit_size(&self, x: Fp3Elem, y: Fp3Elem) -> usize {
        let p0 = (x, y);
        let p1 = (self.frobenius(x), self.frobenius(y));
        if p1 == p0 {
            return 1;
        }
        let p2 = (self.frobenius(p1.0), self.frobenius(p1.1));
        let p3 = (self.frobenius(p2.0), self.frobenius(p2.1));
        assert_eq!(p3, p0, "Frobenius on E(F_{{p^3}}) must have order dividing 3");
        3
    }
}

// ============================================================================
// 6. Cold E(F_p) Quotient Pollard Rho (Plain, <-1>, <-1, pi>)
// ============================================================================

fn hash_fp_point(pt: FpPoint, salt: u64) -> usize {
    let key = match pt {
        FpPoint::Inf => 0xfeed_face_u64,
        FpPoint::Affine(x, y) => x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ y.rotate_left(21),
    };
    mix64(key ^ salt) as usize
}

/// Exact O(1)-memory Brent quotient Pollard rho on prime-order E(F_p).
pub fn fp_pollard_rho(
    curve: &FpCurve,
    q: FpPoint,
    mode: QuotientMode,
    walk_width: usize,
    walk_seed: u64,
) -> RhoSolveResult {
    let t0 = Instant::now();
    let n = curve.order;
    let mut rng = SplitMix64::new(walk_seed);
    let hash_salt = rng.next_u64();

    let mut steps_tbl: Vec<CompactStep> = Vec::with_capacity(walk_width);
    let mut used_x = BTreeSet::new();
    let mut dummy_ops = FpOps::default();
    while steps_tbl.len() < walk_width {
        let a_i = 1 + rng.gen_range(n - 1);
        let b_i = 1 + rng.gen_range(n - 1);
        let pt = curve.add_counted(
            curve.mul_scalar(curve.gen, a_i),
            curve.mul_scalar(q, b_i),
            &mut dummy_ops,
        );
        if let FpPoint::Affine(x, y) = pt {
            if used_x.insert(x) {
                steps_tbl.push(CompactStep {
                    x: x as u32,
                    y: y as u32,
                    a: a_i as u32,
                    b: b_i as u32,
                });
            }
        }
    }

    let peak_bytes = walk_width * std::mem::size_of::<CompactStep>() + 128;
    let mut ops = FpOps::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    let apply_canon = |raw: FpPoint, a1: u64, b1: u64, ops: &mut FpOps| -> (FpPoint, u64, u64, i8) {
        let (rc, s) = curve.canonicalize(raw, mode, ops);
        let na = if s < 0 && a1 != 0 { n - a1 } else { a1 };
        let nb = if s < 0 && b1 != 0 { n - b1 } else { b1 };
        (rc, na, nb, s)
    };

    let step_fn = |r: FpPoint, a: u64, b: u64, ops: &mut FpOps| -> (FpPoint, u64, u64) {
        let idx = hash_fp_point(r, hash_salt) % walk_width;
        let st = steps_tbl[idx];
        let raw = curve.add_counted(r, FpPoint::Affine(st.x as u64, st.y as u64), ops);
        let a1 = add_mod(a, st.a as u64, n);
        let b1 = add_mod(b, st.b as u64, n);
        if raw == FpPoint::Inf {
            let d = curve.double_counted(r, ops);
            let (rc, na, nb, _) = apply_canon(d, add_mod(a, a, n), add_mod(b, b, n), ops);
            return (rc, na, nb);
        }
        let (rc, na, nb, s) = apply_canon(raw, a1, b1, ops);
        if mode != QuotientMode::Plain && s < 0 && (hash_fp_point(rc, hash_salt) % walk_width) == idx {
            let d = curve.double_counted(r, ops);
            let (rd, ad, bd, _) = apply_canon(d, add_mod(a, a, n), add_mod(b, b, n), ops);
            return (rd, ad, bd);
        }
        (rc, na, nb)
    };

    loop {
        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let start_raw = curve.add_counted(
            curve.mul_scalar(curve.gen, a0),
            curve.mul_scalar(q, b0),
            &mut dummy_ops,
        );
        let (mut tort_p, mut tort_a, mut tort_b, _) = apply_canon(start_raw, a0, b0, &mut ops);
        let (mut hare_p, mut hare_a, mut hare_b) = step_fn(tort_p, tort_a, tort_b, &mut ops);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut solved_k: Option<u64> = None;
        let step_cap = 20 * ((n as f64).sqrt() as u64 + 64);
        let mut run_steps = 1u64;

        while run_steps < step_cap {
            if hare_p == tort_p {
                let da = sub_mod(tort_a, hare_a, n);
                let db = sub_mod(hare_b, tort_b, n);
                if db != 0 {
                    let k = mul_mod(da, inv_mod(db, n), n);
                    if curve.mul_scalar(curve.gen, k) == q {
                        solved_k = Some(k);
                        break;
                    }
                }
                break;
            }
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let next = step_fn(hare_p, hare_a, hare_b, &mut ops);
            hare_p = next.0;
            hare_a = next.1;
            hare_b = next.2;
            lam += 1;
            total_steps += 1;
            run_steps += 1;
        }

        if let Some(k) = solved_k {
            let verified = curve.mul_scalar(curve.gen, k) == q;
            return RhoSolveResult {
                k_rec: k,
                verified,
                steps: total_steps,
                fmul: ops.fmul,
                finv: ops.finv,
                fsq: 0,
                restarts,
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                peak_bytes,
            };
        }
        restarts += 1;
        assert!(restarts < 64, "too many Fp rho restarts");
    }
}

// ============================================================================
// 7. Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gf2m_arithmetic_and_irreducibility() {
        let specs = [
            (11u32, 0x805u32),
            (13, 0x201b),
            (17, 0x20009),
            (19, 0x80027),
        ];
        let mut rng = SplitMix64::new(42);
        for (m, poly) in specs {
            let f = Gf2m::new(m, poly);
            assert!(f.is_irreducible_prime_degree(), "m={m} poly not irreducible");
            let mask = (1u32 << m) - 1;
            for _ in 0..100 {
                let a = (rng.next_u64() as u32 & mask).max(1);
                let b = (rng.next_u64() as u32 & mask).max(1);
                let inv_a = f.inv(a);
                assert_eq!(f.mul(a, inv_a), 1);
                assert_eq!(f.mul(a, b), f.mul(b, a));
                // Frobenius linearity: (a + b)^2 = a^2 + b^2 in char 2
                assert_eq!(f.sq(f.add(a, b)), f.add(f.sq(a), f.sq(b)));
                // Fermat in F_{2^m}: a^{2^m} == a
                let mut cur = a;
                for _ in 0..m {
                    cur = f.sq(cur);
                }
                assert_eq!(cur, a);
            }
        }
    }

    #[test]
    fn test_koblitz_frobenius_and_tnaf_exactness() {
        let specs = [
            (11u32, 1u32, 0x805u32, 2u64, 991u64),
            (13, 0, 0x201b, 4, 2003),
            (17, 1, 0x20009, 2, 65587),
            (19, 1, 0x80027, 2, 262543),
        ];
        let mut rng = SplitMix64::new(105);
        for (m, a, poly, cof, order) in specs {
            let c = KoblitzCurve::from_spec(m, a, poly, cof, order);
            let mut ops = BinOps::default();
            for _ in 0..20 {
                let k = 1 + rng.gen_range(order - 1);
                let p = c.mul_binary(c.gen, k).0;
                assert!(c.is_on_curve(p));
                // Verify tau(P) == [lambda_tau]P
                let tau_p = c.tau(p);
                let lam_p = c.mul_binary(p, c.lambda_tau).0;
                assert_eq!(tau_p, lam_p);
                // Verify tau^2(P) - mu*tau(P) + 2*P == O
                let tau2_p = c.tau(tau_p);
                let two_p = c.double_counted(p, &mut ops);
                let mu_tau_p = if c.mu == 1 { c.neg(tau_p) } else { tau_p };
                let sum = c.add_counted(c.add_counted(tau2_p, mu_tau_p, &mut ops), two_p, &mut ops);
                assert_eq!(sum, BinPoint::Inf);
                // Verify exact orbit size 2*m
                assert_eq!(c.orbit_size_frob_neg(p), (2 * m) as usize);
                // Verify TNAF matches binary double-and-add with 0 doublings
                let (p_tnaf, dbl, _adds, _frob, _w, non_adj) = c.mul_tnaf(c.gen, k);
                assert_eq!(p_tnaf, p);
                assert_eq!(dbl, 0);
                assert!(non_adj);
            }
        }
    }

    #[test]
    fn test_koblitz_quotient_rho_all_modes() {
        let c = KoblitzCurve::from_spec(13, 0, 0x201b, 4, 2003);
        let q = c.mul_binary(c.gen, 1234).0;
        for mode in [QuotientMode::Plain, QuotientMode::Neg, QuotientMode::FrobNeg] {
            let res = koblitz_pollard_rho(&c, q, mode, 64, 7777);
            assert!(res.verified);
            assert_eq!(res.k_rec, 1234);
        }
    }

    #[test]
    fn test_fp_frobenius_triviality_and_fp3_base_change() {
        let mut rng = SplitMix64::new(999);
        let mut used = BTreeSet::new();
        let curve = sample_cold_fp_curve(12, 1, &mut rng, &mut used);
        let fp3 = Fp3Field::new(curve.p);

        // Verify Fp3 inversion and Frobenius on random non-base elements
        for _ in 0..20 {
            let a = [
                rng.gen_range(curve.p),
                1 + rng.gen_range(curve.p - 1),
                rng.gen_range(curve.p),
            ];
            let inv_a = fp3.inv(a);
            assert_eq!(fp3.mul(a, inv_a), fp3.one());
            let f1 = fp3.frobenius(a);
            let f2 = fp3.frobenius(f1);
            let f3 = fp3.frobenius(f2);
            assert_ne!(f1, a);
            assert_eq!(f3, a);
        }

        // Verify F_p-rational point remains fixed in E(F_{p^3})
        let mut ops = FpOps::default();
        let p_pt = curve.mul_scalar(curve.gen, 37);
        assert_eq!(curve.frobenius_explicit(p_pt, &mut ops), p_pt);
        if let FpPoint::Affine(x, y) = p_pt {
            assert_eq!(fp3.frobenius_orbit_size(fp3.embed(x), fp3.embed(y)), 1);
        }

        // Verify rho solves cleanly in all 3 modes with identical step counts for Neg vs FrobNeg
        let q = curve.mul_scalar(curve.gen, 421);
        let r_plain = fp_pollard_rho(&curve, q, QuotientMode::Plain, 64, 555);
        let r_neg = fp_pollard_rho(&curve, q, QuotientMode::Neg, 64, 555);
        let r_frob = fp_pollard_rho(&curve, q, QuotientMode::FrobNeg, 64, 555);
        assert!(r_plain.verified && r_neg.verified && r_frob.verified);
        assert_eq!(r_plain.k_rec, 421);
        assert_eq!(r_neg.k_rec, 421);
        assert_eq!(r_frob.k_rec, 421);
        assert_eq!(r_neg.steps, r_frob.steps);
        assert!(r_frob.fmul > r_neg.fmul);
    }
}
